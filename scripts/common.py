"""Shared helpers: paths, chromosome naming, assemblies, allele/strand utilities, TSV I/O."""
from __future__ import annotations

import gzip
import re
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"
DATA = ROOT / "data"
CONFIG = ROOT / "config"

CHROMS = [f"Gm{i:02d}" for i in range(1, 21)]

# Reference assemblies (LegumeInfo / SoyBase Data Store short names).
ASSEMBLIES = {
    "gnm1": "Glyma1.01 / Wm82.a1 (Schmutz et al. 2010); native coordinates of both arrays",
    "gnm2": "Wm82.a2.v1 (Song et al. 2016)",
    "gnm4": "Wm82.a4.v1 (JGI Glycine max v4.0)",
    "gnm5": "Williams 82 assembly 5 (LegumeInfo Wm82.gnm5.NRKG)",
    "gnm6": "Wm82.a6.v1 (Williams 82 ISU-01; LegumeInfo Wm82.gnm6.S97D)",
}
GNMS = list(ASSEMBLIES)

COMP = str.maketrans("ACGTRYKMSWNacgtrykmswn[]/", "TGCAYRMKSWNtgcayrmkswn][/")
IUPAC = {frozenset("AG"): "R", frozenset("CT"): "Y", frozenset("GT"): "K", frozenset("AC"): "M",
         frozenset("CG"): "S", frozenset("AT"): "W"}


def comp(b: str) -> str:
    """Complement of a base (not reversed)."""
    return b.translate(COMP) if isinstance(b, str) else b


def revcomp(s: str) -> str:
    return s.translate(COMP)[::-1]


def norm_chrom(x) -> str | None:
    """'glyma.Wm82.gnm4.Gm01', 'Chr01', 'Gm01', '1' -> 'Gm01'; scaffolds -> None."""
    if x is None or (isinstance(x, float) and np.isnan(x)):
        return None
    s = str(x).strip().split(".")[-1]
    m = re.fullmatch(r"(?:Gm|Chr|chr)?0*(\d{1,2})", s)
    if m and 1 <= int(m.group(1)) <= 20:
        return f"Gm{int(m.group(1)):02d}"
    return None


def top_bot(seq_with_snp: str) -> tuple[str, str, str]:
    """Illumina TOP/BOT designation of a sequence written 5'...[X/Y]...3'.

    Returns (strand, top_a, top_b): strand is 'TOP' when the sequence as written is the TOP
    strand, 'BOT' when its reverse complement is; top_a / top_b are the A and B alleles written
    on the TOP strand (Illumina technical note "TOP/BOT strand and A/B allele", 2006).
    Unambiguous SNPs ([A/C], [A/G], [T/C], [T/G]) are decided by the alleles alone; ambiguous
    ones ([A/T], [C/G]) by walking outwards from the SNP until a pair of flanking bases is not
    itself A/T or C/G. Returns ('', '', '') if undecidable.
    """
    m = re.search(r"\[([ACGT])/([ACGT])\]", seq_with_snp.upper())
    if not m:
        return "", "", ""
    x, y = m.group(1), m.group(2)
    al = {x, y}
    if al in ({"A", "C"}, {"A", "G"}):
        strand = "TOP"
    elif al in ({"T", "C"}, {"T", "G"}):
        strand = "BOT"
    else:
        left, right = seq_with_snp[:m.start()].upper(), seq_with_snp[m.end():].upper()
        strand = ""
        for i in range(1, min(len(left), len(right)) + 1):
            l, r = left[-i], right[i - 1]
            if l not in "ACGT" or r not in "ACGT":
                continue
            weak_l, weak_r = l in "AT", r in "AT"
            if weak_l and not weak_r:
                strand = "TOP"; break
            if not weak_l and weak_r:
                strand = "BOT"; break
        if not strand:
            return "", "", ""
    top = al if strand == "TOP" else {comp(x), comp(y)}
    if top in ({"A", "C"}, {"A", "G"}):
        a, b = "A", (top - {"A"}).pop()
    elif top == {"A", "T"}:
        a, b = "A", "T"
    else:  # {C, G}
        a, b = "C", "G"
    return strand, a, b


def load_yaml(path: Path) -> dict:
    with open(path) as fh:
        return yaml.safe_load(fh)


def write_tsv(df: pd.DataFrame, path: Path, float_format: str = "%.6g") -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if str(path).endswith(".gz"):
        with gzip.GzipFile(path, "wb", mtime=0) as fh:
            fh.write(df.to_csv(sep="\t", index=False, float_format=float_format, lineterminator="\n").encode())
    else:
        df.to_csv(path, sep="\t", index=False, float_format=float_format, lineterminator="\n")
    print(f"  wrote {path.relative_to(ROOT)} ({len(df):,} rows)")


def read_tsv(path: Path, **kw) -> pd.DataFrame:
    return pd.read_csv(path, sep="\t", **kw)


def read_gff_markers(path: Path) -> pd.DataFrame:
    """LIS marker GFF3 -> marker, chrom (raw seqid suffix), pos, strand, alleles, ref_allele.

    The gnm4-6 SoySNP GFF3s carry the strand in column 8 (phase) instead of 7, so both are read.
    """
    rows = []
    with gzip.open(path, "rt") as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            attr = dict(kv.split("=", 1) for kv in f[8].split(";") if "=" in kv)
            strand = f[6] if f[6] in "+-" and f[6] else (f[7] if f[7] in ("+", "-") else "")
            rows.append((attr.get("Name"), f[0].split(".")[-1], int(f[3]), strand,
                         attr.get("alleles", ""), attr.get("ref_allele", "")))
    return pd.DataFrame(rows, columns=["marker", "seqid", "pos", "strand", "alleles", "ref_allele"])
