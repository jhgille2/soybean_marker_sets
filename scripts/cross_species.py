"""Cross-species segments in the USDA collection: how much of each G. soja accession looks like
G. max, how much of each G. max accession looks like G. soja, and what that does to LD decay.

    python scripts/cross_species.py --hmp /path/to/glyma.Wm82.gnm4.div.Song_Hyten_2015.hmp.txt[.gz]
    python scripts/cross_species.py --vcf /path/to/glyma.Wm82.gnm2.div.Song_Hyten_2015.vcf.gz

Either public SoySNP50K genotype file works (Song et al. 2015; neither is committed, see docs/LD.md).
SNPs are matched to data/positions/ by ss_id, so positions are Wm82.a4 whichever file is read.
The script

  1. takes the species groups of data/ld/accession_groups.tsv.gz (made by ld_decay.py),
  2. builds G. soja and G. max reference allele frequencies from those groups, finds diagnostic
     SNPs (|p_soja - p_max| >= 0.6, >= 50 called accessions in each reference),
  3. cuts each chromosome into windows of 25 consecutive diagnostic SNPs and scores every
     accession in every window by a log10 likelihood ratio (soja vs max reference; het calls count
     half of each homozygote): soja-like if LOD > 3, max-like if LOD < -3, otherwise unresolved,
  4. rebuilds the references from accessions that carry < 5% of the other species and paints again
     (two rounds, as in jhgille2/snf_parentage_analysis R/grin_panel.R),
  5. separates foreign windows that are rare in the group (<= 10% of its accessions; candidate
     introgressions) from windows where a foreign-looking haplotype is common (shared ancestral
     haplotypes or diagnostic SNPs that do not separate the species there),
  6. joins runs of foreign windows (max-like in G. soja, soja-like in G. max) into segments, and
  7. recomputes LD decay in admixture-filtered samples of each species, to show how much of the
     species difference in data/ld/ld_decay_summary.tsv depends on admixed accessions.

Outputs go to data/ld/cross_species_*.tsv[.gz]. Random subsampling uses a fixed seed.
"""
from __future__ import annotations

import argparse
import gzip
from pathlib import Path

import numpy as np
import pandas as pd

from common import DATA, ROOT, write_tsv
from ld_decay import (bin_stats, dist_at, empirical_curve, pair_r2, prep, read_hmp, unlinked_r2)

SEED = 20261212
MIN_DIFF, MIN_N, WIN, LOD, MIN_CALLED = 0.6, 50, 25, 3.0, 10
CORE_FOREIGN_MAX = 5.0          # % of the other species allowed in a reference accession
THRESH = (1, 5, 10, 25)          # % foreign genome thresholds reported in the summary
COMMON = 0.10                    # a foreign call is "shared" in a window where > 10% of the group carry it
SEG_WIN = 3                      # long segment = run of >= 3 foreign windows (>= 75 diagnostic SNPs)


# ----------------------------------------------------------------------------- input

def read_vcf(path: Path) -> tuple[pd.DataFrame, list[str], np.ndarray]:
    """Biallelic GT-only VCF -> same layout as read_hmp (0 = REF hom, 2 = ALT hom, 1 het, -1 missing)."""
    cache = path.with_suffix(path.suffix + ".npz")
    if cache.exists():
        z = np.load(cache, allow_pickle=True)
        return pd.DataFrame(z["snps"], columns=["ss_id", "alleles", "chrom", "pos"]), list(z["samples"]), z["G"]
    lut = {b"0/0": 0, b"0|0": 0, b"1/1": 2, b"1|1": 2, b"0/1": 1, b"1/0": 1, b"0|1": 1, b"1|0": 1}
    snps, rows = [], []
    with gzip.open(path, "rb") as fh:
        for line in fh:
            if line.startswith(b"##"):
                continue
            if line.startswith(b"#CHROM"):
                samples = [s.decode() for s in line.rstrip(b"\r\n").split(b"\t")[9:]]
                n = len(samples)
                continue
            f = line.rstrip(b"\r\n").split(b"\t", 9)
            gt = f[9]
            if len(gt) == 4 * n - 1 and f[8] == b"GT":     # fast path: fixed-width diploid calls
                a = np.frombuffer(gt, np.uint8)
                g1, g2 = a[0::4], a[2::4]
                d = np.where((g1 == ord(".")) | (g2 == ord(".")), -1,
                             (g1 == ord("1")).astype(np.int8) + (g2 == ord("1"))).astype(np.int8)
            else:
                d = np.array([lut.get(c.split(b":")[0], -1) for c in gt.split(b"\t")], np.int8)
            rows.append(d)
            snps.append((f[2].decode(), f"{f[3].decode()}/{f[4].decode()}",
                         f[0].decode().split(".")[-1], int(f[1])))
    G = np.vstack(rows)
    snps = np.array(snps, dtype=object)
    np.savez(cache, snps=snps, samples=np.array(samples, dtype=object), G=G)
    return pd.DataFrame(snps, columns=["ss_id", "alleles", "chrom", "pos"]), samples, G


# ----------------------------------------------------------------------------- painting

def ref_freq(G: np.ndarray, cols: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Frequency of the second allele (dosage / 2) and number of called accessions, per SNP."""
    p = np.empty(G.shape[0]); n = np.empty(G.shape[0])
    for i in range(0, G.shape[0], 4000):
        g = G[i:i + 4000][:, cols]
        ok = g >= 0
        n[i:i + 4000] = ok.sum(1)
        p[i:i + 4000] = np.where(ok, g, 0).sum(1) / np.maximum(2 * n[i:i + 4000], 1)
    return p, n


def diagnostic(snps: pd.DataFrame, G, soja_cols, max_cols):
    ps, ns = ref_freq(G, soja_cols)
    pm, nm = ref_freq(G, max_cols)
    ok = (snps.chrom4.str.match(r"Gm\d\d$") & (ns >= MIN_N) & (nm >= MIN_N) & (np.abs(ps - pm) >= MIN_DIFF)).to_numpy()
    d = snps.loc[ok, ["ss_id", "chrom4", "pos4"]].copy()
    d["row"] = np.flatnonzero(ok)
    e = 0.02
    s_, m_ = np.clip(ps[ok], e, 1 - e), np.clip(pm[ok], e, 1 - e)
    d["llr0"], d["llr2"] = np.log10((1 - s_) / (1 - m_)), np.log10(s_ / m_)
    d["llr1"] = (d.llr0 + d.llr2) / 2
    d = d.sort_values(["chrom4", "pos4"]).reset_index(drop=True)
    d["win"] = d.groupby("chrom4").cumcount() // WIN
    d["wid"] = d.chrom4 + ":" + d.win.astype(str)
    return d


def paint(G, d) -> tuple[pd.DataFrame, np.ndarray, np.ndarray]:
    """Window table and [window x accession] LOD and called-SNP matrices."""
    wins = d.groupby("wid", sort=False).agg(chrom=("chrom4", "first"), start=("pos4", "min"),
                                            end=("pos4", "max"), n_diag=("ss_id", "size")).reset_index()
    wins["Mb"] = np.maximum(wins.end - wins.start, 1) / 1e6
    code = pd.factorize(d.wid, sort=False)[0]
    tab = np.vstack([d.llr0, d.llr1, d.llr2])            # dosage x SNP
    g = G[d.row.to_numpy()]                              # SNP x accession
    L = np.where(g >= 0, tab[np.clip(g, 0, 2), np.arange(len(d))[:, None]], 0.0)
    S = np.zeros((len(wins), G.shape[1])); N = np.zeros((len(wins), G.shape[1]))
    np.add.at(S, code, L); np.add.at(N, code, (g >= 0).astype(float))
    return wins, S, N


def calls(S, N) -> np.ndarray:
    """0 missing, 1 max-like, 2 unresolved, 3 soja-like."""
    return np.where(N < MIN_CALLED, 0, np.where(S > LOD, 3, np.where(S < -LOD, 1, 2))).astype(np.int8)


def shared_windows(C, acc) -> tuple[np.ndarray, np.ndarray]:
    """Per window: True where the foreign call is common (> COMMON) among called accessions of the group."""
    out = []
    for grp, code in (("G. soja", 1), ("G. max", 3)):
        c = C[:, (acc.group == grp).to_numpy()]
        out.append((c == code).sum(1) / np.maximum((c > 0).sum(1), 1) > COMMON)
    return out[0], out[1]


def summarise(C, wins, acc: pd.DataFrame) -> pd.DataFrame:
    Mb = wins.Mb.to_numpy()[:, None]
    sh_soja, sh_max = shared_windows(C, acc)
    called = (Mb * (C > 0)).sum(0)
    soja = (Mb * (C == 3)).sum(0); mx = (Mb * (C == 1)).sum(0)
    out = acc[["accession", "group", "label_used"]].copy()
    out["called_Mb"] = called
    out["soja_like_pct"] = 100 * soja / np.maximum(called, 1e-9)
    out["max_like_pct"] = 100 * mx / np.maximum(called, 1e-9)
    out["unresolved_pct"] = 100 - out.soja_like_pct - out.max_like_pct
    is_soja = (out.group == "G. soja").to_numpy()
    out["foreign_pct"] = np.where(is_soja, out.max_like_pct,
                                  np.where(out.group == "G. max", out.soja_like_pct, np.nan))
    rare_s = (Mb * ((C == 1) & ~sh_soja[:, None])).sum(0)
    rare_m = (Mb * ((C == 3) & ~sh_max[:, None])).sum(0)
    out["foreign_rare_pct"] = np.where(is_soja, 100 * rare_s / np.maximum(called, 1e-9),
                                       np.where(out.group == "G. max", 100 * rare_m / np.maximum(called, 1e-9), np.nan))
    return out


def segments(C, wins, acc: pd.DataFrame) -> pd.DataFrame:
    """Runs of consecutive foreign windows on a chromosome (missing windows do not break a run)."""
    rows = []
    chrom = wins.chrom.to_numpy(); st = wins.start.to_numpy(); en = wins.end.to_numpy()
    sh = dict(zip(("G. soja", "G. max"), shared_windows(C, acc)))
    for j, (a, grp) in enumerate(zip(acc.accession, acc.group)):
        if grp not in sh:
            continue
        foreign = 1 if grp == "G. soja" else 3
        c = C[:, j]
        run = []
        for i in range(len(c) + 1):
            end_run = i == len(c) or (c[i] > 0 and (c[i] != foreign or (run and chrom[i] != chrom[run[0]])))
            if end_run and run:
                rows.append((a, grp, chrom[run[0]], st[run[0]], en[run[-1]], len(run), int((~sh[grp][run]).sum())))
                run = []
            if i < len(c) and c[i] == foreign:
                run.append(i)
    s = pd.DataFrame(rows, columns=["accession", "group", "chrom", "start_bp", "end_bp", "n_windows", "n_rare_windows"])
    s["Mb"] = (s.end_bp - s.start_bp) / 1e6
    return s


def summary_table(anc: pd.DataFrame) -> pd.DataFrame:
    """Counts by species group, and by GRIN label within group."""
    rows = []
    lab = anc.label_used.map({"max": "G. max", "soja": "G. soja"}).fillna("")
    for grp in ("G. soja", "G. max", "intermediate"):
        for lab_name, sel in (("all", np.ones(len(anc), bool)),
                              ("GRIN G. soja", (lab == "G. soja").to_numpy()),
                              ("GRIN G. max", (lab == "G. max").to_numpy()),
                              ("no GRIN label", (lab == "").to_numpy())):
            a = anc[(anc.group == grp).to_numpy() & sel]
            if a.empty:
                continue
            r = {"group": grp, "grin_label": lab_name, "n_accessions": len(a),
                 "median_soja_like_pct": a.soja_like_pct.median(), "median_max_like_pct": a.max_like_pct.median(),
                 "median_foreign_pct": a.foreign_pct.median(), "median_foreign_rare_pct": a.foreign_rare_pct.median()}
            f = a.foreign_pct if grp != "intermediate" else np.minimum(a.soja_like_pct, a.max_like_pct)
            for t in THRESH:
                r[f"n_foreign_ge_{t}pct"] = int((f >= t).sum())
            for t in THRESH:
                r[f"n_foreign_rare_ge_{t}pct"] = int((a.foreign_rare_pct >= t).sum())
            r[f"n_segment_ge_{SEG_WIN}_windows"] = int((a.longest_foreign_segment_windows >= SEG_WIN).sum())
            rows.append(r)
    return pd.DataFrame(rows)


# ----------------------------------------------------------------------------- LD sensitivity

def ld_row(G, cols, keep, chrom, pos, rng, name, desc):
    x, v, ix, _ = prep(G, cols, keep)
    d, r2, _ = pair_r2(x, v, chrom[ix], pos[ix], 3e6)
    bg = unlinked_r2(x, v, chrom[ix], rng)
    cr = empirical_curve(bin_stats(d, r2))
    r0 = cr(250.0)
    print(f"  LD {name}: n={len(cols)}, half-decay {dist_at(cr, bg + (r0 - bg) / 2) / 1e3:.1f} kb")
    return {"set": name, "description": desc, "n_accessions": len(cols), "n_snps": len(ix),
            "r2_unlinked": bg, "r2_first_bin": r0, "mean_r2_0_10kb": r2[d < 10e3].mean(),
            "mean_r2_10_25kb": r2[(d >= 10e3) & (d < 25e3)].mean(),
            "mean_r2_50_100kb": r2[(d >= 50e3) & (d < 100e3)].mean(),
            "half_decay_bp": dist_at(cr, bg + (r0 - bg) / 2), "d_r2_0.2_bp": dist_at(cr, 0.2)}


# ----------------------------------------------------------------------------- main

def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    src = ap.add_mutually_exclusive_group(required=True)
    src.add_argument("--hmp", type=Path)
    src.add_argument("--vcf", type=Path)
    ap.add_argument("--n-ld", type=int, default=1000, help="accessions per LD sample set")
    ap.add_argument("--no-ld", action="store_true", help="skip the LD sensitivity sets")
    args = ap.parse_args()
    rng = np.random.default_rng(SEED)
    out = DATA / "ld"

    snps, samples, G = read_hmp(args.hmp) if args.hmp else read_vcf(args.vcf)
    print(f"  {G.shape[0]:,} SNPs x {G.shape[1]:,} accessions")
    pos = pd.read_csv(DATA / "positions" / "marker_positions.tsv.gz", sep="\t", low_memory=False,
                      usecols=["ss_id", "chrom_gnm4", "pos_gnm4"])
    snps = snps.merge(pos, on="ss_id", how="left")
    snps["chrom4"] = snps.chrom_gnm4.fillna("")
    snps["pos4"] = snps.pos_gnm4.fillna(-1).astype(np.int64)

    groups = pd.read_csv(out / "accession_groups.tsv.gz", sep="\t", keep_default_na=False)
    col_of = {s: i for i, s in enumerate(samples)}
    acc = groups[groups.accession.isin(col_of)].reset_index(drop=True)
    cols = acc.accession.map(col_of).to_numpy()
    G = G[:, cols]
    print(f"  {len(acc):,} accessions matched to accession_groups.tsv.gz")

    soja_c = np.flatnonzero((acc.group == "G. soja").to_numpy())
    max_c = np.flatnonzero((acc.group == "G. max").to_numpy())
    for rnd in (1, 2):
        d = diagnostic(snps, G, soja_c, max_c)
        wins, S, N = paint(G, d)
        C = calls(S, N)
        anc = summarise(C, wins, acc)
        print(f"  round {rnd}: {len(soja_c):,} soja / {len(max_c):,} max reference accessions, "
              f"{len(d):,} diagnostic SNPs, {len(wins):,} windows")
        core = (anc.foreign_rare_pct < CORE_FOREIGN_MAX).to_numpy()
        soja_c = np.flatnonzero((acc.group == "G. soja").to_numpy() & core)
        max_c = np.flatnonzero((acc.group == "G. max").to_numpy() & core)

    seg = segments(C, wins, acc)
    sg = seg.groupby("accession").agg(n_foreign_segments=("Mb", "size"), longest_foreign_segment_Mb=("Mb", "max"),
                                      longest_foreign_segment_windows=("n_windows", "max"))
    anc = anc.merge(sg, left_on="accession", right_index=True, how="left")
    anc["n_foreign_segments"] = anc.n_foreign_segments.fillna(0).astype(int)
    anc["longest_foreign_segment_Mb"] = anc.longest_foreign_segment_Mb.fillna(0)
    anc["longest_foreign_segment_windows"] = anc.longest_foreign_segment_windows.fillna(0).astype(int)
    anc["reference_core"] = np.where(anc.group.isin(["G. soja", "G. max"]) & (anc.foreign_rare_pct < CORE_FOREIGN_MAX),
                                     "yes", "no")
    write_tsv(anc.round(3), out / "cross_species_ancestry.tsv.gz", float_format="%.4g")
    write_tsv(seg.round(3), out / "cross_species_segments.tsv.gz", float_format="%.4g")

    write_tsv(summary_table(anc), out / "cross_species_summary.tsv", float_format="%.4g")
    sh_soja, sh_max = shared_windows(C, acc)

    # ---- per window: how often a window is foreign in each species
    is_s = (acc.group == "G. soja").to_numpy(); is_m = (acc.group == "G. max").to_numpy()
    cs, cm = C[:, is_s], C[:, is_m]
    W = wins[["chrom", "start", "end", "n_diag"]].rename(columns={"start": "start_bp", "end": "end_bp"})
    W["soja_called"] = (cs > 0).sum(1)
    W["soja_max_like_frac"] = (cs == 1).sum(1) / np.maximum(W.soja_called, 1)
    W["max_called"] = (cm > 0).sum(1)
    W["max_soja_like_frac"] = (cm == 3).sum(1) / np.maximum(W.max_called, 1)
    W["max_unresolved_frac"] = (cm == 2).sum(1) / np.maximum(W.max_called, 1)
    W["shared_in_soja"] = np.where(sh_soja, "yes", "no")
    W["shared_in_max"] = np.where(sh_max, "yes", "no")
    write_tsv(W, out / "cross_species_windows.tsv.gz", float_format="%.4g")

    # ---- LD decay with and without admixed accessions
    if not args.no_ld:
        keep = (snps.chrom4.str.match(r"Gm\d\d$") & (snps.pos4 > 0)).to_numpy()
        order = np.lexsort((snps.pos4.to_numpy(), snps.chrom4.to_numpy()))
        Go, keep, ch, p4 = G[order], keep[order], snps.chrom4.to_numpy()[order], snps.pos4.to_numpy(float)[order]
        f = anc.foreign_rare_pct.to_numpy()
        ld = []
        for sp, tag in (("G. soja", "soja"), ("G. max", "max")):
            g = (anc.group == sp).to_numpy()
            sets = {f"{tag}_all": (g, f"{sp}, any foreign share"),
                    f"{tag}_clean": (g & (f < CORE_FOREIGN_MAX), f"{sp}, < {CORE_FOREIGN_MAX:g}% rare foreign genome"),
                    f"{tag}_admixed": (g & (f >= 10), f"{sp}, >= 10% rare foreign genome")}
            for name, (sel, desc) in sets.items():
                idx = np.flatnonzero(sel)
                if len(idx) < 100:
                    continue
                take = np.sort(rng.choice(idx, min(args.n_ld, len(idx)), replace=False))
                ld.append(ld_row(Go, take, keep, ch, p4, rng, name, desc))
        write_tsv(pd.DataFrame(ld), out / "cross_species_ld.tsv", float_format="%.4g")


if __name__ == "__main__":
    main()
