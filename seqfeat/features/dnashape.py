# seqfeat/features/dnashape.py
from __future__ import annotations

import json
import logging
import shutil
import subprocess
from dataclasses import dataclass
from pathlib import Path
from typing import Optional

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


def _write_fasta(path: Path, records: list[tuple[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8") as f:
        for sid, seq in records:
            f.write(f">{sid}\n")
            for i in range(0, len(seq), 60):
                f.write(seq[i : i + 60] + "\n")


def _center_window(seq: str, window_size: int, center_index: Optional[int] = None) -> tuple[str, int, int, bool]:
    """
    Return a fixed-size window around center_index.

    The current default center policy is middle-of-sequence. For paired ref/alt
    FASTA this corresponds to the common MPRA convention that the variant is
    centered in each sequence.

    Returns:
        (window_seq, start_0based, end_0based_exclusive, truncated)
    """
    seq = str(seq).upper()
    n = len(seq)
    if window_size <= 0 or n <= window_size:
        return seq, 0, n, False

    if center_index is None:
        center_index = n // 2

    # For an even window such as 200, this gives 100 bp to the left of the
    # center index and 100 positions total after start, yielding exactly 200 bp.
    start = int(center_index) - (window_size // 2)
    end = start + window_size

    if start < 0:
        start = 0
        end = window_size
    if end > n:
        end = n
        start = n - window_size

    return seq[start:end], start, end, True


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
        if not ctx.fasta1 and not (ctx.extra or {}).get("input_fasta_deferred", False):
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

    def _prepare_dnashape_fasta(self, ctx: FeatureContext, fasta_path: Path, seq_records: list[tuple[str, str]]) -> tuple[Path, list[str]]:
        """
        Apply DNAshape-only fixed-window preprocessing when requested.

        This writes a separate FASTA for DNAshape and does not modify the
        sanitized/chunk FASTA used by other feature families.
        """
        config = ctx.config
        outdir = Path(config.outdir)
        prefix = config.prefix
        seq_ids = [sid for sid, _seq in seq_records]

        window_size = getattr(config, "dnashape_window_size", None)
        center_policy = str(getattr(config, "dnashape_center_policy", "middle") or "middle").lower()

        stats = {
            "enabled": False,
            "window_size": window_size,
            "center_policy": center_policy,
            "input_fasta": str(fasta_path),
            "dnashape_fasta": str(fasta_path),
            "n_sequences": len(seq_records),
            "n_truncated": 0,
            "n_unchanged": len(seq_records),
            "input_min_len": min((len(seq) for _sid, seq in seq_records), default=0),
            "input_max_len": max((len(seq) for _sid, seq in seq_records), default=0),
            "output_min_len": min((len(seq) for _sid, seq in seq_records), default=0),
            "output_max_len": max((len(seq) for _sid, seq in seq_records), default=0),
            "applies_only_to": "dnashape",
        }

        if window_size is None:
            if ctx.extra is not None:
                ctx.extra["dnashape_preprocess_stats"] = stats
            return fasta_path, seq_ids

        try:
            window_size = int(window_size)
        except Exception as e:
            raise ValueError(f"--dnashape-window-size must be an integer; got {window_size!r}") from e

        if window_size <= 0:
            raise ValueError(f"--dnashape-window-size must be positive; got {window_size}")

        if center_policy != "middle":
            raise ValueError(
                f"Unsupported --dnashape-center-policy {center_policy!r}. "
                "Current supported value is 'middle'."
            )

        windowed: list[tuple[str, str]] = []
        starts: list[int] = []
        ends: list[int] = []
        n_truncated = 0
        for sid, seq in seq_records:
            # Default center behavior for both single and paired feature calls:
            # use the sequence midpoint. In paired mode, ref/alt are passed to
            # DnaShapeFeature separately, so this centers each side independently.
            win_seq, start, end, truncated = _center_window(seq, window_size=window_size, center_index=None)
            windowed.append((sid, win_seq))
            starts.append(start)
            ends.append(end)
            if truncated:
                n_truncated += 1

        dnashape_fa = outdir / f"{prefix}.dnashape.window{window_size}.fa"
        _write_fasta(dnashape_fa, windowed)

        stats.update(
            {
                "enabled": True,
                "window_size": window_size,
                "dnashape_fasta": str(dnashape_fa),
                "n_truncated": n_truncated,
                "n_unchanged": len(seq_records) - n_truncated,
                "output_min_len": min((len(seq) for _sid, seq in windowed), default=0),
                "output_max_len": max((len(seq) for _sid, seq in windowed), default=0),
                "window_start_min_0based": min(starts) if starts else None,
                "window_start_max_0based": max(starts) if starts else None,
                "window_end_min_0based_exclusive": min(ends) if ends else None,
                "window_end_max_0based_exclusive": max(ends) if ends else None,
            }
        )

        stats_path = outdir / f"{prefix}.dnashape.preprocess.json"
        stats_path.write_text(json.dumps(stats, indent=2), encoding="utf-8")
        stats["stats_path"] = str(stats_path)

        if ctx.extra is not None:
            ctx.extra["dnashape_preprocess_stats"] = stats

        log.info(
            "DNAshape fixed-window preprocessing: window_size=%s center_policy=%s truncated=%d unchanged=%d input_len=%s-%s output_len=%s-%s fasta=%s",
            window_size,
            center_policy,
            stats["n_truncated"],
            stats["n_unchanged"],
            stats["input_min_len"],
            stats["input_max_len"],
            stats["output_min_len"],
            stats["output_max_len"],
            dnashape_fa,
        )
        return dnashape_fa, seq_ids

    def compute(self, ctx: FeatureContext) -> pd.DataFrame:
        assert ctx.fasta1 is not None
        fasta_path = Path(ctx.fasta1)

        seq_records = [(sid, seq) for sid, seq in _iter_fasta(str(fasta_path))]
        seq_ids = [sid for sid, _seq in seq_records]
        dnashape_fasta_path, seq_ids = self._prepare_dnashape_fasta(ctx, fasta_path, seq_records)

        # Enforce uniform length after optional DNAshape-only windowing.
        lengths = {len(seq) for _sid, seq in _iter_fasta(str(dnashape_fasta_path))}
        if len(lengths) != 1:
            raise ValueError(
                f"dnashape requires uniform sequence length within the (chunk) FASTA; got lengths={sorted(lengths)}. "
                "Use --dnashape-window-size 200 for DNAshape fixed-window preprocessing, split inputs by length, or disable dnashape."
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

fa_path <- "{dnashape_fasta_path.as_posix()}"
out_tsv <- "{out_tsv.as_posix()}"

fa <- readDNAStringSet(fa_path)
sequence_names <- names(fa)

pred_inter <- getShape(fa_path, shapeType=c({','.join([f"'{x}'" for x in inter])}))
pred_intra <- getShape(fa_path, shapeType=c({','.join([f"'{x}'" for x in intra])}))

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

        # Ensure order matches the original FASTA order (important for merges)
        df = df.reindex(seq_ids)

        # Prefix columns for SeqFeat namespacing
        df.columns = [f"dnashape.{c}" for c in df.columns]

        # Return standard: seq_id column + features
        df.insert(0, "seq_id", df.index)
        df.reset_index(drop=True, inplace=True)

        log.info("DNAshape computed for %d sequences (%d columns)", len(df), df.shape[1] - 1)
        return df
