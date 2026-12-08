"""Extract the R and Python code in docs/LD_METHODS.md into runnable scripts, or compare their outputs.

    python docs/ld_methods/tangle.py                  # writes ld_methods.R and ld_methods.py here
    python docs/ld_methods/tangle.py --compare A B    # compare two output folders (R vs Python)
"""
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
DOC = HERE.parent / "LD_METHODS.md"
HEADER = "{c} Generated from docs/LD_METHODS.md by docs/ld_methods/tangle.py. Edit the document, not this file.\n" \
         "{c} Run from the repository root: {cmd} docs/ld_methods/{name} /path/to/hapmap.hmp.txt OUT_DIR\n\n"


def tangle():
    text = DOC.read_text()
    for lang, name, c, cmd in (("r", "ld_methods.R", "#", "Rscript"), ("python", "ld_methods.py", "#", "python")):
        blocks = re.findall(rf"^```{lang}\n(.*?)^```", text, flags=re.S | re.M)
        (HERE / name).write_text(HEADER.format(c=c, cmd=cmd, name=name) + "\n\n".join(b.rstrip() + "\n" for b in blocks))
        print(f"wrote {name}: {len(blocks)} blocks")


def compare(a, b, rtol=1e-4):
    import pandas as pd
    bad = 0
    for f in ("accession_groups.tsv", "ld_bins.tsv", "ld_summary.tsv", "array_tagging.tsv"):
        x = pd.read_csv(Path(a) / f, sep="\t", keep_default_na=False)
        y = pd.read_csv(Path(b) / f, sep="\t", keep_default_na=False)
        if x.shape != y.shape or list(x.columns) != list(y.columns):
            print(f"{f}: shape or columns differ {x.shape} {y.shape}"); bad += 1; continue
        n_diff = 0
        for c in x.columns:
            xn, yn = pd.to_numeric(x[c], errors="coerce"), pd.to_numeric(y[c], errors="coerce")
            if xn.notna().any():
                diff = ~(((xn - yn).abs() <= rtol * yn.abs().clip(lower=1e-12)) | (xn.isna() & yn.isna()))
            else:
                diff = x[c].astype(str) != y[c].astype(str)
            if diff.any():
                print(f"{f}: column {c} differs in {int(diff.sum())} rows, e.g. {x[c][diff].iloc[0]} vs {y[c][diff].iloc[0]}")
                n_diff += int(diff.sum())
        print(f"{f}: {len(x)} rows, {'identical' if n_diff == 0 else str(n_diff) + ' differences'} (relative tolerance {rtol})")
        bad += n_diff > 0
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    if len(sys.argv) == 4 and sys.argv[1] == "--compare":
        compare(sys.argv[2], sys.argv[3])
    else:
        tangle()
