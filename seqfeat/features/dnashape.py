# seqfeat/features/dnashape.py
from __future__ import annotations

import logging
import shutil
import subprocess
from dataclasses import dataclass
from pathlib import Path

import pandas as pd

from .base import FeatureContext

log = logging.getLogger("seqfeat.features.dnashape")


def _iter_fasta(path: str):
    """Minimal FASTA iterator yielding (seq_id, seq_str). (same as gc.py)"""
    name = None
    seq_chunks = []
    with open(path, "r") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(seq_chunks)
                name = line[1:].split()[0]
                seq_chunks = []
            else:
                seq_chunks.append(line)
    if name is not None:
        yield name, "".join(seq_chunks)


DEFAULT_INTER = ["HelT", "Rise", "Roll", "Shift", "Slide", "Tilt"]
DEFAULT_INTRA = ["Buckle", "Opening", "ProT", "Shear", "Stagger", "Stretch", "MGW"]


@dataclass
class DnaShapeFeature:
    """
    DNA shape features using DNAshapeR.

    Output columns (pipeline will namespace as dnashape.*):
      - seq_id
      - HelT.nt1 ... HelT.ntN (etc.)
      - ...
      (N depends on DNAshapeR output lengths; NA filled with 0 in R)
    """
    name: str = "dnashape"

    def check_deps(self, ctx: FeatureContext) -> None:
        if not ctx.fasta1:
            raise RuntimeError("FASTA input (fasta1) is required for DnaShapeFeature but was not provided/found.")
        if shutil.which("Rscript") is None:
            raise RuntimeError("dnashape requires Rscript in PATH")

        # fail fast if packages missing
        r = (
            "suppressPackageStartupMessages({"
            "library(DNAshapeR); library(Biostrings)"
            "}); cat('OK\\n')"
        )
        p = subprocess.run(["Rscript", "-e", r], capture_output=True, text=True)
        if p.returncode != 0:
            raise RuntimeError(
                "dnashape requires R packages DNAshapeR and Biostrings.\n"
                f"R stderr:\n{p.stderr}"
            )

    def compute(self, ctx: FeatureContext) -> pd.DataFrame:
        assert ctx.fasta1 is not None
        fasta_path = Path(ctx.fasta1)

        # Enforce uniform length (recommended; matches your roadmap note)
        seq_ids = []
        lengths = set()
        for sid, seq in _iter_fasta(str(fasta_path)):
            seq_ids.append(sid)
            lengths.add(len(seq))
        if len(lengths) != 1:
            raise ValueError(
                f"dnashape requires uniform sequence length within the (chunk) FASTA; got lengths={sorted(lengths)}. "
                "Split inputs by length or disable dnashape."
            )

        outdir = Path(ctx.config.outdir)
        outdir.mkdir(parents=True, exist_ok=True)
        
        
        prefix = ctx.config.prefix
        out_tsv = outdir / f"{prefix}.dnashape.tsv"
        r_script = outdir / f"{prefix}.dnashape.R"

        inter = DEFAULT_INTER
        intra = DEFAULT_INTRA

        # Write an R script that mirrors your current pipeline script, but TSV + cleanup scoped
        r_code = f"""
suppressPackageStartupMessages({{
  library(DNAshapeR)
  library(Biostrings)
}})

fa_path <- "{fasta_path.as_posix()}"
out_tsv <- "{out_tsv.as_posix()}"

fa <- readDNAStringSet(fa_path)
sequence_names <- names(fa)

pred_inter <- getShape(fa_path, shapeType=c({",".join([f"'{x}'" for x in inter])}))
pred_intra <- getShape(fa_path, shapeType=c({",".join([f"'{x}'" for x in intra])}))

to_mat <- function(lst) {{
  lapply(lst, function(X) {{
    X[is.na(X)] <- 0
    rownames(X) <- sequence_names
    return(X)
  }})
}}

pred_inter_list <- to_mat(pred_inter)
pred_intra_list <- to_mat(pred_intra)

add_cols <- function(lst) {{
  out <- list()
  for (nm in names(lst)) {{
    X <- lst[[nm]]
    colnames(X) <- paste0(nm, ".nt", seq_len(ncol(X)))
    out[[nm]] <- X
  }}
  return(out)
}}

pred_inter_named <- add_cols(pred_inter_list)
pred_intra_named <- add_cols(pred_intra_list)

pred_inter_df <- do.call(cbind, pred_inter_named)
pred_intra_df <- do.call(cbind, pred_intra_named)
pred <- cbind(pred_inter_df, pred_intra_df)

write.table(pred, file=out_tsv, sep="\\t", quote=FALSE, col.names=TRUE, row.names=TRUE)

# Cleanup DNAshapeR proc files created next to the FASTA (dnaShapeR writes fa_path..*)
procfiles <- list.files(dirname(fa_path), pattern = paste0(basename(fa_path), "\\\\..*"), full.names=TRUE)
if (length(procfiles) > 0) {{
  suppressWarnings(file.remove(procfiles))
}}
"""
        r_script.write_text(r_code)

        p = subprocess.run(["Rscript", str(r_script)], capture_output=True, text=True)
        if p.returncode != 0:
            raise RuntimeError(f"dnashape Rscript failed.\nSTDERR:\n{p.stderr}\nSTDOUT:\n{p.stdout}")

        # Read TSV with rownames = seq_id
        df = pd.read_csv(out_tsv, sep="\t", index_col=0)

        # Ensure order matches the FASTA order (important for merges)
        df = df.reindex(seq_ids)

        # Prefix columns for SeqFeat namespacing
        df.columns = [f"dnashape.{c}" for c in df.columns]

        # Return standard: seq_id column + features
        df.insert(0, "seq_id", df.index)
        df.reset_index(drop=True, inplace=True)

        log.info("DNAshape computed for %d sequences (%d columns)", len(df), df.shape[1] - 1)
        return df
