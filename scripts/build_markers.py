"""Build the marker, position, join, allele-conversion and manifest tables from data/raw/.

    python scripts/build_markers.py

Inputs (all under data/raw/, see config/sources.yaml):
  lis_markers/   SoyBase / LegumeInfo marker GFF3s for SoySNP50K and SoySNP6K on gnm1, 2, 4, 5, 6
  soybasedata/   tables from jhgille2/SoybaseData (50K metadata and flanking sequence, 50K/6K
                 positional tables, dbSNP names, the 6K Illumina manifest fields and A/B table)
"""
from __future__ import annotations

import re

import numpy as np
import pandas as pd

from common import DATA, GNMS, RAW, comp, revcomp, norm_chrom, read_gff_markers, top_bot, write_tsv

SB = RAW / "soybasedata"
LIS = RAW / "lis_markers"
OUT_M, OUT_J, OUT_C, OUT_A = DATA / "markers", DATA / "joins", DATA / "conversions", DATA / "manifests"


def ss(x) -> str:
    """715578923 / 'ss715578923' -> 'ss715578923'."""
    s = str(x).strip()
    return s if s.startswith("ss") else f"ss{int(float(s))}"


# ----------------------------------------------------------------------------- inputs

def load_meta() -> pd.DataFrame:
    m = pd.read_csv(SB / "SNPChip50KMetadata.csv.gz", dtype=str)
    m.columns = [c.strip() for c in m.columns]
    d = pd.read_csv(SB / "SNPChip50KData.csv.gz", dtype=str)
    d = d.rename(columns={d.columns[12]: "regions_note"})
    d["ss_id"] = d["ss.ID"].map(ss)
    m = m.merge(d[["ss_id", "SNP.ID", "SNP.ID.Simple", "Wm82.a2.v1.Gene.ID", "Wm82.a2.v1.Gene.Regions",
                   "regions_note"]], on="SNP.ID", how="left", validate="1:1")
    assert m.ss_id.notna().all() and not m.ss_id.duplicated().any()
    return m


def load_positions() -> pd.DataFrame:
    """Wide table: one row per ss id, chrom/pos/strand/ref allele on each assembly."""
    out = None
    for g in GNMS:
        parts = []
        for s in ("SoySNP50K", "SoySNP6K"):
            f = LIS / f"Wm82.{g}.mrk.{s}" / f"glyma.Wm82.{g}.mrk.{s}.gff3.gz"
            if f.exists():
                parts.append(read_gff_markers(f).assign(src=s))
        p = pd.concat(parts)
        # the same ss id in both GFF3s must agree
        chk = p.groupby("marker")[["seqid", "pos"]].nunique()
        bad = chk[(chk.seqid > 1) | (chk.pos > 1)]
        if len(bad):
            print(f"  WARN {g}: {len(bad)} ss ids with different positions in the 50K and 6K GFF3; 50K kept")
        p = p.sort_values("src").drop_duplicates("marker")  # SoySNP50K first
        p["chrom"] = p.seqid.map(norm_chrom)
        p["chrom"] = p.chrom.fillna(p.seqid)  # keep scaffold names (gnm2 has some)
        p["gff_strand"] = p.strand
        if g == "gnm1":
            p["strand"] = "+"
            p["ref_allele"] = p.alleles.str.split("/").str[0]
        p = p.rename(columns={"marker": "ss_id", "chrom": f"chrom_{g}", "pos": f"pos_{g}",
                              "strand": f"strand_{g}", "ref_allele": f"ref_{g}"})
        p = p[["ss_id", f"chrom_{g}", f"pos_{g}", f"strand_{g}", f"ref_{g}"]]
        out = p if out is None else out.merge(p, on="ss_id", how="outer")
    # Strand of the probe (the flanking sequence as written, gnm1 orientation) on each assembly.
    # gnm4 / gnm6: the GFF3 strand (checked against marker order). gnm2 / gnm5: the GFF3s have no usable
    # strand, so it is the gnm4 strand times the local orientation of the assembly against gnm4 (both
    # judged from marker order), falling back to the orientation against gnm1.
    for g in ("gnm4", "gnm6"):
        inferred = orientation(out, "gnm1", g)
        gff = out[f"strand_{g}"].fillna("")
        agree = (gff == inferred) & (inferred != "")
        print(f"  {g}: GFF3 strand agrees with the orientation inferred from marker order for "
              f"{agree.sum():,} / {(inferred != '').sum():,}")
        out[f"strand_{g}"] = np.where(gff != "", gff, inferred)
    for g in ("gnm2", "gnm5"):
        via4 = orientation(out, "gnm4", g)
        s4 = out.strand_gnm4.fillna("")
        a = np.where((via4 != "") & (s4 != ""), np.where(via4 == s4, "+", "-"), "")
        b_ = orientation(out, "gnm1", g)
        both = (a != "") & (b_ != "")
        print(f"  {g}: strand via gnm4 agrees with strand via gnm1 for {(a[both] == b_[both]).sum():,} / {both.sum():,}")
        out[f"strand_{g}"] = np.where(a != "", a, b_)
    for g in GNMS[1:]:
        out.loc[out[f"pos_{g}"].isna(), f"strand_{g}"] = ""
    out["ref_gnm2"] = ""
    for g in ("gnm4", "gnm6"):
        # the LIS ref_allele of gnm4 / gnm6 is written in marker orientation; restate it on the + strand
        minus = out[f"strand_{g}"] == "-"
        out.loc[minus, f"ref_{g}"] = out.loc[minus, f"ref_{g}"].map(comp)
    return out


def orientation(p: pd.DataFrame, ref: str, g: str, k: int = 3) -> np.ndarray:
    """'+' / '-' = marker lies in a block collinear with / inverted between assemblies `ref` and `g`.

    Judged from the k markers on each side in `ref` order on the same chromosome in both assemblies
    (majority sign of the ref-vs-g slope); '' when fewer than two neighbours are informative.
    """
    res = pd.Series("", index=p.index)
    q = p[(p[f"chrom_{ref}"] == p[f"chrom_{g}"]) & p[f"pos_{g}"].notna() & p[f"pos_{ref}"].notna()]
    q = q.sort_values([f"chrom_{ref}", f"pos_{ref}"])
    for _, c in q.groupby(f"chrom_{ref}"):
        x, y = c[f"pos_{ref}"].to_numpy(float), c[f"pos_{g}"].to_numpy(float)
        n = len(c)
        sgn = np.zeros(n)
        cnt = np.zeros(n)
        for off in range(1, k + 1):
            for d in (off, -off):
                j = np.arange(n) + d
                ok = (j >= 0) & (j < n)
                jj = np.clip(j, 0, n - 1)
                dx, dy = x[jj] - x, y[jj] - y
                good = ok & (dx != 0) & (np.abs(dy) < 2e6)
                sgn += np.where(good, np.sign(dx * dy), 0)
                cnt += good
        lab = np.where(cnt >= 2, np.where(sgn > 0, "+", np.where(sgn < 0, "-", "")), "")
        res.loc[c.index] = lab
    return res.to_numpy()


def load_6k() -> pd.DataFrame:
    ab = pd.read_csv(SB / "snp_ab_conversion_6k.csv.gz", dtype=str)
    pos = pd.read_csv(SB / "snp_6k_pos_information.csv.gz", dtype=str)
    pos["ss_id"] = pos.ss_id.map(ss)
    k = ab.merge(pos[["ss_id", "snp_name"]].rename(columns={"snp_name": "name"}), on="name", how="left",
                 validate="1:1")
    assert k.ss_id.notna().all(), "6K names without ss id"
    return k


# ----------------------------------------------------------------------------- build

def main() -> None:
    meta = load_meta()
    pos = load_positions()
    k6 = load_6k()
    db = pd.read_csv(SB / "dbSNPConversion.csv.gz", dtype=str)
    l6 = pd.read_csv(SB / "LinkageMap6k.csv.gz", dtype=str)
    nam = pd.read_csv(SB / "NAM_imputed_linkage_map.csv.gz", dtype=str)

    m = meta.copy()
    m["snp_name"] = m["SNP.ID"]
    m["short_name"] = m["SNP.ID.Simple"]
    m["allele_name"] = m.snp_name.str.replace("BARC_1.01_", "", regex=False)  # Gm01_2033_G_A (6K manifest Name)
    m["wm82_allele"] = m["Williams.82.allele"]
    m["alt_allele"] = m["Alternative.allele"]
    m["flank_seq"] = m["sequence.flanking.SNP_60bp"].str.strip()
    m["on_array"] = m["Bead.type.success.Y_N"].map({"Y": "yes", "N": "no"})
    m["in_6k"] = np.where(m.ss_id.isin(k6.ss_id), "yes", "no")
    m = m.merge(k6[["ss_id", "name"]].rename(columns={"name": "name_6k"}), on="ss_id", how="left")
    m = m.merge(pos, on="ss_id", how="left")

    # ---- consistency checks of names, alleles and assembly reference alleles
    nm = m.snp_name.str.extract(r"BARC_1\.01_(Gm\d\d|scaffold_\d+)_(\d+)_([ACGT])_([ACGT])")
    assert (nm[0] == m.Chromosome).all() and (nm[1] == m.Coordinate).all()
    assert (nm[2] == m.wm82_allele).all() and (nm[3] == m.alt_allele).all()
    fl = m.flank_seq.str.extract(r"\[([ACGT])/([ACGT])\]")
    assert (fl[0] == m.wm82_allele).all() and (fl[1] == m.alt_allele).all(), "flank alleles != name alleles"
    assert ((m.chrom_gnm1 == m.Chromosome) | m.chrom_gnm1.isna()).all()
    for g in ("gnm4", "gnm5", "gnm6"):
        has = m[f"ref_{g}"].notna() & (m[f"ref_{g}"] != "")
        minus = m[f"strand_{g}"] == "-"
        exp = np.where(minus, m.wm82_allele.map(comp), m.wm82_allele)
        alt = np.where(minus, m.alt_allele.map(comp), m.alt_allele)
        isw, isa = (m[f"ref_{g}"] == exp) & has, (m[f"ref_{g}"] == alt) & has
        m[f"check_{g}"] = np.where(~has, "", np.where(isw, "wm82", np.where(isa, "alt", "mismatch")))
        print(f"  {g}: {has.sum():,} placed, {minus.sum():,} on - strand; assembly base = Wm82 allele "
              f"{isw.sum():,}, = alternative allele {isa.sum():,}, neither {(has & ~isw & ~isa).sum():,}")

    # ---- TOP/BOT and A/B from the flanking sequence (forward = gnm1 + strand)
    tb = m.flank_seq.map(top_bot)
    m["fwd_strand_topbot"] = tb.str[0]
    m["top_a"], m["top_b"] = tb.str[1], tb.str[2]
    m["a_allele_fwd"] = np.where(m.fwd_strand_topbot == "TOP", m.top_a, m.top_a.map(comp))
    m["b_allele_fwd"] = np.where(m.fwd_strand_topbot == "TOP", m.top_b, m.top_b.map(comp))
    m.loc[m.fwd_strand_topbot == "", ["a_allele_fwd", "b_allele_fwd"]] = ""
    amb = m.apply(lambda r: {r.wm82_allele, r.alt_allele} in ({"A", "T"}, {"C", "G"}), axis=1)
    m["snp_class"] = np.where(amb, "ambiguous_" + m.wm82_allele.str.cat(m.alt_allele).map(
        lambda s: "AT" if set(s) == {"A", "T"} else "CG"), "unambiguous")

    # ---- 6K manifest comparison: the 6K manifest's A/B (forward orientation) vs derived
    k = k6.set_index("ss_id")
    sel = m.ss_id.isin(k.index)
    man_a = m.loc[sel, "ss_id"].map(k.a_allele)
    agree = (man_a.values == m.loc[sel, "a_allele_fwd"].values)
    print(f"  6K: derived A allele agrees with the Illumina 6K manifest for {agree.sum():,} / {sel.sum():,}")
    m["ab_source"] = np.where(sel, "BARCSoySNP6K manifest", "derived from flanking sequence")
    m.loc[sel, "a_allele_fwd"] = man_a.values
    m.loc[sel, "b_allele_fwd"] = m.loc[sel, "ss_id"].map(k.b_allele).values
    m["ab_matches_derived"] = ""
    m.loc[sel, "ab_matches_derived"] = np.where(agree, "yes", "no")

    # ---- dbSNP rs ids (6K linkage map table only) and the Wm82.a2 style names
    rs = dict(zip(l6["Submitted.SNP.ID.ss"], l6["Reference.SNP.ID.rs"]))
    m["rs_id"] = m.ss_id.map(rs).fillna("")
    nam50 = nam[nam.ssid.str.startswith("ss715")]
    m["name_gnm2"] = m.ss_id.map(dict(zip(nam50.ssid, nam50.ID_Wm82a2))).fillna("")
    a2 = m.chrom_gnm2.notna() & m.chrom_gnm2.str.match(r"Gm\d\d$")
    fill = a2 & (m.name_gnm2 == "")
    m.loc[fill, "name_gnm2"] = ("Chr" + m.loc[fill, "chrom_gnm2"].str[2:] + "_" +
                                m.loc[fill, "pos_gnm2"].astype("Int64").astype(str) + "_" +
                                m.loc[fill, "wm82_allele"] + "_" + m.loc[fill, "alt_allele"])
    m["short_name_gnm2"] = np.where(a2, m.chrom_gnm2 + "_" + m.pos_gnm2.astype("Int64").astype(str), "")

    m["_c"] = m.Coordinate.astype(int)
    m = m.sort_values(["Chromosome", "_c"]).drop(columns="_c")

    # ============================================================ markers
    cols = ["ss_id", "snp_name", "allele_name", "short_name", "rs_id", "on_array", "in_6k", "name_6k",
            "chrom_gnm1", "pos_gnm1", "wm82_allele", "alt_allele", "snp_class", "flank_seq",
            "priority_group", "snp_score", "index_score", "polymorphic", "gene_region_gnm1",
            "gene_id_gnm2", "gene_region_gnm2", "maf_landrace", "maf_elite", "maf_gmax", "maf_gsoja",
            "maf_landrace_elite_gsoja"]
    mk = m.rename(columns={"Priority.group": "priority_group", "SNP.score": "snp_score",
                           "Index.score": "index_score", "Polymorphism": "polymorphic",
                           "Position.in.the.gene": "gene_region_gnm1", "Wm82.a2.v1.Gene.ID": "gene_id_gnm2",
                           "Wm82.a2.v1.Gene.Regions": "gene_region_gnm2", "MAF.in.Landrace": "maf_landrace",
                           "MAF.in.Elite": "maf_elite", "MAF.in.G.max": "maf_gmax", "MAF.in.G.Soja": "maf_gsoja",
                           "MAF.in.Landrace.Elite.and.G.Soja": "maf_landrace_elite_gsoja",
                           "regions_note": "assembly_note"})
    mk["polymorphic"] = mk.polymorphic.str.strip().replace({"Y": "yes", "N": "no", "Unknown": "unknown"})
    mk["chrom_gnm1"] = mk.chrom_gnm1.fillna(mk.Chromosome)
    mk["pos_gnm1"] = mk.pos_gnm1.fillna(mk.Coordinate.astype(int)).astype(int)
    write_tsv(mk[cols], OUT_M / "soysnp50k.tsv.gz")

    # 6K table
    s6 = k6.merge(m[["ss_id", "snp_name", "short_name", "rs_id"] + [f"{c}_{g}" for g in GNMS for c in ("chrom", "pos")]],
                  on="ss_id", how="left")
    s6 = s6.rename(columns={"name": "name_6k", "ilmn_id": "ilmn_id_6k", "snp_name": "snp_name_50k"})
    s6["genetic_cM_wyandot"] = s6.ss_id.map(dict(zip(l6["Submitted.SNP.ID.ss"], l6["Genetic.position.cM"])))
    pred = pd.read_csv(SB / "ChipSNPsPredictedLinkagePositions.csv.gz", dtype=str)
    s6["predicted_cM_lpmerge"] = s6.name_6k.map(dict(zip(pred.SNP_LongName, pred.PredictLinkagePos))).astype(float).round(3)
    s6 = s6.sort_values(["chrom_gnm1", "pos_gnm1"])
    cols6 = ["name_6k", "ss_id", "snp_name_50k", "short_name", "rs_id", "ilmn_id_6k"] + \
            [f"{c}_{g}" for g in GNMS for c in ("chrom", "pos")] + ["genetic_cM_wyandot", "predicted_cM_lpmerge"]
    for g in GNMS:
        s6[f"pos_{g}"] = s6[f"pos_{g}"].astype("Int64")
    write_tsv(s6[cols6], OUT_M / "soysnp6k.tsv")

    # ============================================================ positions
    pcols = ["ss_id", "snp_name", "marker_sets"] + [f"{c}_{g}" for g in GNMS for c in ("chrom", "pos", "strand", "ref")] + \
            [f"check_{g}" for g in ("gnm4", "gnm5", "gnm6")]
    m["marker_sets"] = np.where(m.in_6k == "yes", "SoySNP50K;SoySNP6K", "SoySNP50K")
    pp = m.copy()
    for g in GNMS:
        pp[f"pos_{g}"] = pp[f"pos_{g}"].astype("Int64")
    pp = pp.rename(columns={f"ref_{g}": f"ref_{g}" for g in GNMS})
    write_tsv(pp[pcols], DATA / "positions" / "marker_positions.tsv.gz")

    # liftover summary between assemblies
    rows = []
    for g in GNMS:
        on_chr = pp[f"chrom_{g}"].isin([f"Gm{i:02d}" for i in range(1, 21)])
        for s, sub in (("SoySNP50K_on_array", pp[pp.on_array == "yes"]), ("SoySNP50K_designed", pp),
                       ("SoySNP6K", pp[pp.in_6k == "yes"])):
            oc = on_chr.loc[sub.index]
            same = (sub[f"chrom_{g}"] == sub.chrom_gnm1).loc[oc]
            rows.append({"marker_set": s, "assembly": g, "n_markers": len(sub), "n_placed": int(sub[f"pos_{g}"].notna().sum()),
                         "n_on_chromosome": int(oc.sum()), "n_minus_strand": int((sub[f"strand_{g}"] == "-").sum()),
                         "n_other_chromosome_than_gnm1": int((~same).sum())})
    write_tsv(pd.DataFrame(rows), DATA / "positions" / "placement_summary.tsv")

    # ============================================================ joins
    j = s6[["name_6k", "ilmn_id_6k", "ss_id", "snp_name_50k", "short_name", "rs_id"]].merge(
        m[["ss_id", "allele_name", "name_gnm2", "short_name_gnm2", "wm82_allele", "alt_allele"]], on="ss_id", how="left")
    j["same_alleles"] = np.where(j.name_6k == j.allele_name, "yes", "no")
    j = j[["name_6k", "ilmn_id_6k", "ss_id", "rs_id", "snp_name_50k", "short_name", "name_gnm2", "short_name_gnm2",
           "wm82_allele", "alt_allele", "same_alleles"]]
    write_tsv(j, OUT_J / "snp6k_to_snp50k.tsv")

    # long alias table: every identifier seen for a marker -> ss id
    al = []
    def add(series_alias, series_ss, kind):
        d = pd.DataFrame({"alias": series_alias.astype(str), "ss_id": series_ss.values, "alias_type": kind})
        al.append(d[(d.alias != "") & (d.alias != "nan")])
    add(m.ss_id, m.ss_id, "ss_id")
    add(m.snp_name, m.ss_id, "snp50k_name_gnm1")
    add(m.allele_name, m.ss_id, "snp_name_gnm1_no_prefix")
    add(m.short_name, m.ss_id, "short_name_gnm1")
    add(m.name_gnm2, m.ss_id, "snp_name_gnm2")
    add(m.short_name_gnm2, m.ss_id, "short_name_gnm2")
    add(m.rs_id, m.ss_id, "dbsnp_rs")
    add(m.ss_id.str[2:], m.ss_id, "ss_number")
    add(k6.ilmn_id, k6.ss_id, "ilmn_id_6k")
    add(l6["SNPName.Glyma.Wm82.a1"], l6["Submitted.SNP.ID.ss"], "barc_a1_name")
    add(l6["SNPName.Glyma.Wm82.a2"], l6["Submitted.SNP.ID.ss"], "barc_a2_name")
    for g in ("gnm4", "gnm6"):
        ok = pp[f"chrom_{g}"].fillna("").str.match(r"Gm\d\d$")
        add(pp.loc[ok, f"chrom_{g}"] + "_" + pp.loc[ok, f"pos_{g}"].astype(str), pp.loc[ok, "ss_id"], f"short_name_{g}")
    A = pd.concat(al).drop_duplicates(["alias", "ss_id"])
    A = A[A.ss_id.isin(m.ss_id)]
    A["ambiguous"] = np.where(A.alias.duplicated(keep=False), "yes", "no")
    A = A[["alias", "alias_type", "ss_id", "ambiguous"]].sort_values(["ss_id", "alias_type"])
    write_tsv(A, OUT_J / "marker_aliases.tsv.gz")

    # ============================================================ conversions
    cv = m[["ss_id", "snp_name", "in_6k", "wm82_allele", "alt_allele", "snp_class", "fwd_strand_topbot", "top_a",
            "top_b", "a_allele_fwd", "b_allele_fwd", "ab_source", "ab_matches_derived"]].copy()
    for g in GNMS:
        flip = m[f"strand_{g}"] == "-"
        placed = m[f"pos_{g}"].notna()
        cv[f"a_allele_{g}"] = np.where(~placed, "", np.where(flip, m.a_allele_fwd.map(comp), m.a_allele_fwd))
        cv[f"b_allele_{g}"] = np.where(~placed, "", np.where(flip, m.b_allele_fwd.map(comp), m.b_allele_fwd))
    cv["ref_is_a_gnm4"] = np.where(m.pos_gnm4.isna(), "", np.where(cv.a_allele_gnm4 == m.ref_gnm4, "yes", "no"))
    cv = cv.rename(columns={"a_allele_fwd": "a_allele_gnm1fwd", "b_allele_fwd": "b_allele_gnm1fwd"})
    cv = cv.drop(columns=["a_allele_gnm1", "b_allele_gnm1"])
    write_tsv(cv, OUT_C / "allele_codes.tsv.gz")

    # long genotype lookup: AA/AB/BB -> nucleotide genotype in each orientation
    gl = []
    for code, (x, y) in {"AA": ("a", "a"), "AB": ("a", "b"), "BB": ("b", "b")}.items():
        d = pd.DataFrame({"ss_id": cv.ss_id, "ab_genotype": code})
        d["top_genotype"] = cv[f"top_{x}"] + cv[f"top_{y}"]
        for o in ["gnm1fwd", "gnm2", "gnm4", "gnm5", "gnm6"]:
            d[f"{o}_genotype"] = cv[f"{x}_allele_{o}"] + cv[f"{y}_allele_{o}"]
        gl.append(d)
    G = pd.concat(gl)
    G["ab_genotype"] = pd.Categorical(G.ab_genotype, ["AA", "AB", "BB"])
    G = G.sort_values(["ss_id", "ab_genotype"]).astype(str)
    write_tsv(G, OUT_C / "genotype_lookup.tsv.gz")

    # ============================================================ manifest fields
    man6 = k6.rename(columns={"name": "Name", "ilmn_id": "IlmnID", "ilmn_strand_3": "IlmnStrand", "snp": "SNP",
                              "forward_reverse": "SourceStrand_FR"})
    man6 = man6.merge(m[["ss_id", "chrom_gnm1", "pos_gnm1", "flank_seq"]], on="ss_id", how="left")
    man6 = man6.rename(columns={"chrom_gnm1": "Chr", "pos_gnm1": "MapInfo", "flank_seq": "SourceSeq"})
    man6["Chr"] = man6.Chr.str.replace(r"^Gm0?", "", regex=True)
    tbmap = dict(zip(m.ss_id, m.fwd_strand_topbot))
    man6["TopGenomicSeq"] = [to_top(s, tbmap[i]) for s, i in zip(man6.SourceSeq, man6.ss_id)]
    man6 = man6[["IlmnID", "Name", "IlmnStrand", "SNP", "SourceStrand_FR", "Chr", "MapInfo", "SourceSeq", "TopGenomicSeq",
                 "ss_id", "a_allele", "b_allele"]].rename(columns={"a_allele": "A_allele_gnm1fwd", "b_allele": "B_allele_gnm1fwd"})
    write_tsv(man6, OUT_A / "soysnp6k_manifest.tsv")

    man50 = m[["allele_name", "snp_name", "ss_id", "on_array", "chrom_gnm1", "pos_gnm1", "flank_seq", "fwd_strand_topbot",
               "top_a", "top_b", "a_allele_fwd", "b_allele_fwd", "ab_source"]].copy()
    man50["Chr"] = man50.chrom_gnm1.str.replace(r"^Gm0?", "", regex=True)
    man50["SNP_TOP"] = "[" + man50.top_a + "/" + man50.top_b + "]"
    man50.loc[man50.top_a == "", "SNP_TOP"] = ""
    man50["TopGenomicSeq"] = [to_top(s, t) for s, t in zip(man50.flank_seq, man50.fwd_strand_topbot)]
    man50 = man50.rename(columns={"allele_name": "Name", "snp_name": "Name_BARC", "pos_gnm1": "MapInfo",
                                  "flank_seq": "SourceSeq", "fwd_strand_topbot": "SourceStrand_TopBot",
                                  "a_allele_fwd": "A_allele_gnm1fwd", "b_allele_fwd": "B_allele_gnm1fwd"})
    man50 = man50[["Name", "Name_BARC", "ss_id", "on_array", "Chr", "MapInfo", "SourceSeq", "SourceStrand_TopBot",
                   "SNP_TOP", "TopGenomicSeq", "A_allele_gnm1fwd", "B_allele_gnm1fwd", "ab_source"]]
    write_tsv(man50, OUT_A / "soysnp50k_manifest_fields.tsv.gz")


def to_top(seq: str, strand: str) -> str:
    """Write a '5'..[X/Y]..3'' sequence on its TOP strand ('' if TOP/BOT is undecidable)."""
    if strand == "TOP":
        return seq
    if strand != "BOT":
        return ""
    q = re.search(r"\[([ACGT])/([ACGT])\]", seq)
    return f"{revcomp(seq[q.end():])}[{comp(q.group(1))}/{comp(q.group(2))}]{revcomp(seq[:q.start()])}"


if __name__ == "__main__":
    main()
