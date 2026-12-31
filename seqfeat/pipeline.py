from __future__ import annotations

import json
import hashlib
import logging
import os
import random
import re
import shlex
import shutil
import subprocess
import sys
import time
from dataclasses import asdict, replace
from pathlib import Path
from typing import Any, Dict, Iterable, List, Optional, Tuple

import numpy as np
import pandas as pd

from .assets import (
    ensure_genome_fasta,
    ensure_motif_db_multi,
    resolve_deepbind_assets,
    validate_resolved_deepbind_assets,
)
from .features.base import FeatureContext
from .features.registry import resolve_features, resolve_feature_names
from .input_reader import detect_format, read_bed, read_fasta, read_vcf_tsv
from .logging_utils import ProgressLogger
from .model_types import Config
from .slurm_lifecycle import SlurmLifecycle, current_lifecycle
from .slurm_failures import diagnose_failure, stderr_wait_seconds
from .slurm_backpressure import (
    BackpressureSettings, SubmissionBackpressure, SubmissionDeferred,
    is_qos_submit_rejection,
)
from .normalize import bed_to_fasta, vcf_to_ref_alt_fastas
from .sanitize import sanitize_bed, sanitize_fasta, sanitize_vcf_tsv, write_id_map
from .fimo_streaming import summarize_fimo_sig_hits_sparse
from .streaming_merge import (
    StreamingTsvSource,
    build_streaming_source,
    read_tsv_header,
    stream_merge_feature_tables,
    stream_select_columns,
)

log = logging.getLogger("seqfeat.pipeline")

FIMO_QVALUE_CUTOFF_DEFAULT = 0.05


# ------------------------------------------------------------------
# Final-output memory/I/O knobs
# ------------------------------------------------------------------
def _env_int(name: str, default: int) -> int:
    """Parse positive integer environment variables with a safe fallback."""
    val = os.environ.get(name)
    if val is None:
        return default
    try:
        out = int(str(val).strip())
        return out if out > 0 else default
    except Exception:
        return default


# Final features.tsv is already written sequentially by pandas, but chunksize
# limits peak text-formatting buffers during very wide TSV output.
SEQFEAT_FINAL_TSV_CHUNKSIZE = _env_int("SEQFEAT_FINAL_TSV_CHUNKSIZE", 5000)

def _tail_text_file(path: Path, n_lines: int = 200) -> str:
    """
    Return the last n_lines of a text file.

    Safe for missing files, empty files, and non-UTF8 bytes.
    """
    try:
        if not path.exists():
            return f"[missing file: {path}]"

        if path.stat().st_size == 0:
            return f"[empty file: {path}]"

        with open(path, "rb") as fh:
            fh.seek(0, os.SEEK_END)
            fh.seek(max(0, fh.tell() - 1024 * 1024), os.SEEK_SET)
            data = fh.read(1024 * 1024)

        text = data.decode("utf-8", errors="replace")
        lines = text.splitlines()

        if len(lines) <= n_lines:
            return "\n".join(lines)

        return "\n".join(lines[-n_lines:])

    except Exception as e:
        return f"[could not read {path}: {e!r}]"


def _log_child_slurm_failure(
    *,
    chunk_id: str,
    feature_name: str,
    job_id: str,
    state: str,
    exit_code: str,
    stdout_path: Path,
    stderr_path: Path,
    recommendation: Optional[str] = None,
    failure_class: Optional[str] = None,
    retryable: Optional[bool] = None,
    tail_lines: int = 200,
) -> None:
    """
    Print useful child Slurm logs into the main SeqFeat run log.

    This is intentionally called before raising RuntimeError, so the user can
    diagnose the failure from the main wrapper/progress logs without manually
    opening each child .err/.out file.
    """
    stderr_tail = _tail_text_file(stderr_path, n_lines=tail_lines)
    stdout_tail = _tail_text_file(stdout_path, n_lines=tail_lines)

    msg = (
        "\n"
        "============================================================\n"
        "Slurm child job failed\n"
        f"  chunk   : {chunk_id}\n"
        f"  feature : {feature_name}\n"
        f"  job_id  : {job_id}\n"
        f"  state   : {state}\n"
        f"  exit    : {exit_code}\n"
        f"  class   : {failure_class or _classify_slurm_failure(feature_name, state, exit_code)}\n"
        f"  retryable_by_default: {retryable if retryable is not None else _is_recoverable_slurm_state(state)}\n"
        f"  recommendation: {recommendation or _feature_aware_slurm_recommendation(feature_name, state, exit_code)}\n"
        f"  stderr  : {stderr_path}\n"
        f"  stdout  : {stdout_path}\n"
        "------------------------------------------------------------\n"
        "Useful manual inspection commands:\n"
        f'ERR="{stderr_path}"\n'
        f'OUT="{stdout_path}"\n'
        'echo "=== Child stderr ==="\n'
        'cat "$ERR"\n'
        'echo\n'
        'echo "=== Child stdout ==="\n'
        'cat "$OUT"\n'
        "------------------------------------------------------------\n"
        f"=== Child stderr: last {tail_lines} lines ===\n"
        f"{stderr_tail}\n"
        "------------------------------------------------------------\n"
        f"=== Child stdout: last {tail_lines} lines ===\n"
        f"{stdout_tail}\n"
        "============================================================"
    )

    log.error(msg)

    try:
        _progress(msg)
    except Exception:
        pass

# Diff writer controls. Larger row batches are faster but use more RAM.
SEQFEAT_DIFF_ROW_BATCH_SIZE = _env_int("SEQFEAT_DIFF_ROW_BATCH_SIZE", 1000)
SEQFEAT_DIFF_MAX_CELLS_PER_BATCH = _env_int("SEQFEAT_DIFF_MAX_CELLS_PER_BATCH", 20_000_000)

SLURM_TERMINAL_STATES = {
    "BOOT_FAIL",
    "CANCELLED",
    "COMPLETED",
    "DEADLINE",
    "FAILED",
    "NODE_FAIL",
    "OUT_OF_MEMORY",
    "PREEMPTED",
    "REVOKED",
    "TIMEOUT",
}


# -----------------------------
# helpers: json + fasta writer
# -----------------------------
def _atomic_write_text(path: Path, text: str) -> None:
    """Write text through a .tmp file, then atomically rename."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp_path = path.with_name(path.name + ".tmp")
    tmp_path.unlink(missing_ok=True)
    tmp_path.write_text(text)
    _atomic_replace(tmp_path, path)


def _write_json(path: Path, obj: Any) -> None:
    """Atomically write JSON to avoid partial metadata after killed jobs."""
    _atomic_write_text(Path(path), json.dumps(obj, indent=2, default=str) + "\n")


def _atomic_replace(tmp_path: Path, final_path: Path) -> None:
    """Atomically promote a validated temporary file to its final path."""
    final_path.parent.mkdir(parents=True, exist_ok=True)
    os.replace(str(tmp_path), str(final_path))


def _atomic_to_csv(df: pd.DataFrame, path: Path, **kwargs: Any) -> None:
    """Write a dataframe through a .tmp file, then atomically rename."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp_path = path.with_name(path.name + ".tmp")
    tmp_path.unlink(missing_ok=True)
    df.to_csv(tmp_path, **kwargs)
    _atomic_replace(tmp_path, path)


def _count_tsv_rows_and_cols(path: Path) -> tuple[int, int, list[str]]:
    """Return data-row count, column count, and header for a TSV file."""
    path = Path(path)
    with path.open("r", encoding="utf-8", errors="replace") as fh:
        header_line = fh.readline()
        if not header_line:
            return 0, 0, []
        header = header_line.rstrip("\n\r").split("\t")
        n_rows = sum(1 for _ in fh)
    return n_rows, len(header), header


def _read_tsv_seq_ids(path: Path) -> list[str]:
    """Read only ``seq_id`` from a TSV while streaming rows.

    This deliberately avoids ``pandas.read_csv(usecols=["seq_id"])``.  On very
    wide SeqFeat tables the Python CSV engine still tokenizes the complete row
    before discarding unrequested columns, which can transiently consume many
    gigabytes during validation.
    """
    path = Path(path)
    seq_ids: list[str] = []
    with path.open("r", encoding="utf-8", errors="replace") as fh:
        header_line = fh.readline()
        if not header_line:
            return seq_ids
        header = header_line.rstrip("\n\r").split("\t")
        try:
            seq_idx = header.index("seq_id")
        except ValueError as exc:
            raise ValueError(f"TSV is missing required seq_id column: {path}") from exc

        if seq_idx == 0:
            for line in fh:
                value, sep, _rest = line.partition("\t")
                if not sep:
                    value = value.rstrip("\n\r")
                seq_ids.append(value)
        else:
            maxsplit = seq_idx + 1
            for line_no, line in enumerate(fh, start=2):
                parts = line.rstrip("\n\r").split("\t", maxsplit)
                if len(parts) <= seq_idx:
                    raise ValueError(
                        f"TSV row {line_no} has no seq_id field at column {seq_idx + 1}: {path}"
                    )
                seq_ids.append(parts[seq_idx])
    return seq_ids


def _columns_hash(columns: Iterable[str]) -> str:
    """Stable hash for detecting same-count but different-order schemas."""
    h = hashlib.sha256()
    for c in columns:
        h.update(str(c).encode("utf-8", errors="replace"))
        h.update(b"\0")
    return h.hexdigest()


def _write_table_status(path: Path, *, table_path: Path, expected_rows: Optional[int] = None) -> Dict[str, Any]:
    """Write a small validation/status JSON for a feature chunk table."""
    n_rows, n_cols, columns = _count_tsv_rows_and_cols(table_path)
    status = {
        "table_path": str(table_path),
        "n_rows": int(n_rows),
        "n_cols": int(n_cols),
        "columns": columns,
        "columns_hash": _columns_hash(columns),
        "expected_rows": int(expected_rows) if expected_rows is not None else None,
        "row_count_ok": (int(n_rows) == int(expected_rows)) if expected_rows is not None else None,
    }
    _write_json(path, status)
    return status


def _validate_tsv_table(
    path: Path,
    *,
    expected_rows: Optional[int] = None,
    expected_cols: Optional[int] = None,
    expected_seq_ids: Optional[list[str]] = None,
    require_seq_id: bool = True,
) -> tuple[bool, str, Dict[str, Any]]:
    """Validate a TSV by exact row/column counts and, optionally, seq_id identity/order."""
    path = Path(path)
    info: Dict[str, Any] = {
        "path": str(path),
        "exists": path.exists(),
        "expected_rows": expected_rows,
        "expected_cols": expected_cols,
    }
    if not path.exists():
        return False, "missing", info
    if path.stat().st_size == 0:
        return False, "empty", info
    try:
        n_rows, n_cols, header = _count_tsv_rows_and_cols(path)
    except Exception as e:
        return False, f"could_not_read:{e}", info

    info.update({"n_rows": n_rows, "n_cols": n_cols, "columns": header})
    if require_seq_id and "seq_id" not in header:
        return False, "missing_seq_id_column", info
    if expected_rows is not None and int(n_rows) != int(expected_rows):
        return False, f"row_count_mismatch:observed={n_rows}:expected={expected_rows}", info
    if expected_cols is not None and int(n_cols) != int(expected_cols):
        return False, f"column_count_mismatch:observed={n_cols}:expected={expected_cols}", info
    if expected_seq_ids is not None:
        try:
            observed_seq_ids = _read_tsv_seq_ids(path)
        except Exception as e:
            return False, f"could_not_read_seq_id:{e}", info
        info["observed_seq_ids"] = len(observed_seq_ids)
        dup_n = len(observed_seq_ids) - len(set(observed_seq_ids))
        info["duplicated_seq_ids"] = dup_n
        if dup_n:
            return False, f"duplicated_seq_ids:{dup_n}", info
        if observed_seq_ids != [str(x) for x in expected_seq_ids]:
            return False, "seq_id_order_or_set_mismatch", info
    elif require_seq_id:
        try:
            observed_seq_ids = _read_tsv_seq_ids(path)
            dup_n = len(observed_seq_ids) - len(set(observed_seq_ids))
            info["duplicated_seq_ids"] = dup_n
            if dup_n:
                return False, f"duplicated_seq_ids:{dup_n}", info
        except Exception as e:
            return False, f"could_not_read_seq_id:{e}", info
    return True, "ok", info


def _write_run_plan(config: Config, extra: Dict[str, Any] | None = None) -> Path:
    plan = asdict(config)
    if extra:
        plan.update(extra)
    outdir = Path(config.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    out_path = outdir / f"{config.prefix}.run_plan.json"
    _write_json(out_path, plan)
    return out_path


def _write_fasta_records(out_fa: Path, records: Iterable[Any]) -> None:
    out_fa.parent.mkdir(parents=True, exist_ok=True)
    with open(out_fa, "w") as f:
        for r in records:
            f.write(f">{r.name}\n")
            s = str(r.seq)
            for i in range(0, len(s), 60):
                f.write(s[i : i + 60] + "\n")


def _replace_non_acgt_with_n_records(records: Iterable[Any]) -> List[Any]:
    """Return FASTA records with every non-A/C/G/T base replaced by N.

    This is used only for DeepBind child inputs. The parent sanitized FASTA and
    other feature-family inputs are not modified.
    """
    out: List[Any] = []
    for r in records:
        seq = "".join((base.upper() if base.upper() in {"A", "C", "G", "T"} else "N") for base in str(r.seq))
        out.append(replace(r, seq=seq))
    return out


def _read_seq_ids_from_fasta(path: Optional[Path]) -> List[str]:
    ids: List[str] = []
    if path is None or not Path(path).exists():
        return ids
    with open(path) as f:
        for line in f:
            if line.startswith(">"):
                ids.append(line[1:].strip().split()[0])
    return ids


def _dnashape_eligible_from_fasta(records) -> bool:
    if not records:
        return False
    lens = {len(r.seq) for r in records}
    return len(lens) == 1


def _dnashape_window_enabled(config: Config) -> bool:
    return getattr(config, "dnashape_window_size", None) is not None


def _chunk_ranges(n: int, chunk_size: int) -> List[Tuple[int, int]]:
    if n <= 0:
        return []
    chunk_size = max(1, int(chunk_size))
    out: List[Tuple[int, int]] = []
    for start in range(0, n, chunk_size):
        end = min(n - 1, start + chunk_size - 1)
        out.append((start, end))
    return out


def _parse_seq_index(seq_id: str) -> int:
    try:
        if str(seq_id).startswith("seq"):
            return int(str(seq_id)[3:])
        return int(seq_id)
    except Exception:
        return 0


def _slug(s: str) -> str:
    s = str(s).strip()
    s = re.sub(r"[^A-Za-z0-9]+", "_", s)
    return s.strip("_").lower() or "db"


def _alias_db(s: str) -> str:
    s = str(s).strip()
    s = re.sub(r"[^A-Za-z0-9]+", "_", s)
    return s.strip("_").upper() or "DB"


def _safe_col_token(s: str) -> str:
    s = str(s).strip()
    s = re.sub(r"[^A-Za-z0-9]+", "_", s)
    return s.strip("_") or "NA"


def _parse_meme_motifs_for_schema(meme_path: Path) -> list[tuple[str, str]]:
    """
    Parse motif_id and motif_alt_id from a MEME motif file.

    MEME motif lines usually look like:
        MOTIF M02678_2.00 SPIB
        MOTIF MA0139.1 CTCF

    Returns:
        [(motif_id, motif_alt_id), ...]
    """
    motifs: list[tuple[str, str]] = []

    with open(meme_path, "r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            line = line.strip()
            if not line.startswith("MOTIF "):
                continue

            parts = line.split(maxsplit=2)
            if len(parts) < 2:
                continue

            motif_id = parts[1]
            motif_alt_id = parts[2] if len(parts) >= 3 else motif_id
            motifs.append((motif_id, motif_alt_id))

    # De-duplicate while preserving order
    seen = set()
    out: list[tuple[str, str]] = []
    for x in motifs:
        if x not in seen:
            seen.add(x)
            out.append(x)

    return out


def _expected_fimo_sig_columns_from_motif_dbs(
    *,
    motif_dbs: list[str],
    motif_db_paths: list[Path],
    mode: str,
) -> list[str]:
    """
    Build deterministic fimo_sig columns from the requested motif DBs,
    independent of whether motifs are significant in the current FASTA.
    """
    expected: list[str] = []

    if mode == "paired":
        sides = ["input1", "input2"]
    else:
        sides = [None]

    for db_label, db_path in zip(motif_dbs, motif_db_paths):
        db_alias = _alias_db(db_label)

        for motif_id, motif_alt_id in _parse_meme_motifs_for_schema(Path(db_path)):
            token = (
                f"{db_alias}_"
                f"motif_id_{_safe_col_token(motif_id)}_"
                f"alt_id_{_safe_col_token(motif_alt_id)}"
            )

            for side in sides:
                if side is None:
                    expected.append(f"fimo_sig.n_{token}")
                    expected.append(f"fimo_sig.score_{token}")
                else:
                    expected.append(f"fimo_sig.{side}.n_{token}")
                    expected.append(f"fimo_sig.{side}.score_{token}")

    return sorted(set(expected))


def _add_missing_schema_columns(
    df: pd.DataFrame,
    expected_cols: list[str],
    *,
    fill_value: float = 0.0,
) -> pd.DataFrame:
    """
    Add missing columns in bulk to avoid pandas fragmentation.
    """
    missing = [c for c in expected_cols if c not in df.columns]

    if not missing:
        return df

    filler = pd.DataFrame(fill_value, index=df.index, columns=missing)
    return pd.concat([df, filler], axis=1)


def _sort_feature_columns_deterministically(df: pd.DataFrame) -> pd.DataFrame:
    """
    Keep seq_id first, sort all feature columns deterministically.
    """
    if "seq_id" not in df.columns:
        return df.loc[:, sorted(df.columns)]

    cols = ["seq_id"] + sorted([c for c in df.columns if c != "seq_id"])
    return df.loc[:, cols]


def _normalize_motif_db(motif_db) -> list[str]:
    if motif_db is None:
        return []
    toks: list[str] = []
    if isinstance(motif_db, str):
        toks = [p.strip() for p in motif_db.split(",") if p.strip()]
    else:
        for x in motif_db:
            if x is None:
                continue
            for p in str(x).split(","):
                p = p.strip()
                if p:
                    toks.append(p)
    seen = set()
    out: list[str] = []
    for t in toks:
        if t not in seen:
            seen.add(t)
            out.append(t)
    return out


def _resolve_motif_db_paths(config: Config) -> Optional[list[Path]]:
    if "fimo" not in resolve_feature_names(config.features):
        return None
    motif_dbs = _normalize_motif_db(getattr(config, "motif_db", None))
    if not motif_dbs:
        return None

    paths = ensure_motif_db_multi(
        ",".join(motif_dbs),
        config.asset_dir,
        auto_download=(not config.no_auto_download),
        cisbp_species=getattr(config, "motif_species", "Homo_sapiens"),
    )

    if len(paths) != len(motif_dbs):
        raise RuntimeError(
            f"Resolved motif DB count mismatch: got {len(paths)} paths for "
            f"{len(motif_dbs)} requested motif DB entries."
        )
    return [Path(p).resolve() for p in paths]


def _resolve_pipeline_deepbind_assets(config: Config) -> dict:
    return resolve_deepbind_assets(
        Path(config.asset_dir),
        auto_download=(not config.no_auto_download),
        zenodo_record=getattr(
            config, "deepbind_zenodo_record", "18573851"
        ),
        species=getattr(config, "deepbind_species", "hs"),
        tech=getattr(config, "deepbind_tech", "ChIP-seq,SELEX"),
    )


def _expected_deepbind_chunk_header(
    descriptor: dict,
    mode: str,
) -> list[str]:
    """Construct the exact ordered DeepBind chunk schema."""
    model_ids = descriptor["model_ids"]

    if (
        not isinstance(model_ids, list)
        or not model_ids
        or len(model_ids) != len(set(model_ids))
    ):
        raise RuntimeError("Invalid DeepBind model schema")

    if mode == "single":
        return ["seq_id"] + [
            f"deepbind.{mid}" for mid in model_ids
        ]

    if mode == "paired":
        return ["seq_id"] + [
            f"deepbind.{side}.{mid}"
            for side in ("input1", "input2")
            for mid in model_ids
        ]

    raise RuntimeError(f"Unsupported DeepBind mode: {mode}")


def _validate_deepbind_chunk_header(
    table_path: Path,
    descriptor: dict,
    mode: str,
) -> tuple[bool, str]:
    """Validate model identity and ordering without loading matrix rows."""
    import csv

    expected = _expected_deepbind_chunk_header(
        descriptor, mode
    )

    try:
        with Path(table_path).open(
            "r", encoding="utf-8", newline=""
        ) as handle:
            observed = next(
                csv.reader(handle, delimiter="\t"),
                [],
            )
    except (OSError, UnicodeError, csv.Error) as exc:
        return False, f"DeepBind header unreadable: {exc}"

    if observed == expected:
        return True, "DeepBind ordered model schema verified"

    missing = sorted(set(expected) - set(observed))
    unexpected = sorted(set(observed) - set(expected))

    duplicates = len(observed) - len(set(observed))

    first_mismatch = next(
        (
            i for i, (a, b) in enumerate(
                zip(expected, observed)
            )
            if a != b
        ),
        min(len(expected), len(observed)),
    )

    return False, (
        "DeepBind chunk schema mismatch: "
        f"expected_columns={len(expected)}, "
        f"observed_columns={len(observed)}, "
        f"duplicate_columns={duplicates}, "
        f"first_mismatch_index={first_mismatch}, "
        f"missing={missing[:10]}, "
        f"unexpected={unexpected[:10]}"
    )


def _read_parent_deepbind_assets(payload: Dict[str, Any]) -> dict:
    if "_slurm_child_deepbind_assets" not in payload:
        raise RuntimeError(
            "DeepBind child requires parent-resolved assets. "
            "Regenerate the child configuration using the current pipeline."
        )

    return validate_resolved_deepbind_assets(
        payload["_slurm_child_deepbind_assets"]
    )


def _read_parent_motif_paths(payload: Dict[str, Any], motif_dbs: list[str]) -> list[Path]:
    """Workers use exact parent-resolved databases; never provision them again."""
    raw = payload["_slurm_child_motif_db_paths"]
    if not isinstance(raw, list) or len(raw) != len(motif_dbs) or not raw:
        raise RuntimeError("Invalid parent-resolved motif database path list")
    paths = [Path(p) for p in raw]
    for label, path in zip(motif_dbs, paths):
        if not path.is_absolute():
            raise RuntimeError(f"Parent-resolved motif DB path must be absolute: {path}")
        if not path.is_file() or path.stat().st_size == 0:
            raise RuntimeError(f"Resolved motif DB missing/empty: {path} (from {label})")
        with path.open("rb") as handle:
            if not handle.read(1):
                raise RuntimeError(f"Resolved motif DB missing/empty: {path} (from {label})")
    return paths


# -----------------------------
# paired helpers
# -----------------------------
def _namespace_feature_columns(df: pd.DataFrame, feat_name: str, side: Optional[str] = None) -> pd.DataFrame:
    rename: dict[str, str] = {}
    for c in df.columns:
        if c == "seq_id":
            continue
        sc = str(c)

        if sc.startswith(f"{feat_name}."):
            rest = sc[len(feat_name) + 1 :]
        else:
            rest = sc

        if side:
            rename[c] = f"{feat_name}.{side}.{rest}"
        else:
            rename[c] = f"{feat_name}.{rest}"
    return df.rename(columns=rename)


def _select_side_columns(df: pd.DataFrame, side: str) -> pd.DataFrame:
    cols = ["seq_id"] + [c for c in df.columns if f".{side}." in c]
    cols = [c for c in cols if c in df.columns]
    return df.loc[:, cols].copy()


def _paired_suffix_sets(df: pd.DataFrame, tag: str) -> tuple[set[str], set[str]]:
    s1 = {
        c[len(f"{tag}.input1.") :]
        for c in df.columns
        if c.startswith(f"{tag}.input1.")
    }
    s2 = {
        c[len(f"{tag}.input2.") :]
        for c in df.columns
        if c.startswith(f"{tag}.input2.")
    }
    return s1, s2


def _validate_paired_feature_columns(df: pd.DataFrame, tag: str, *, strict: bool = False) -> None:
    s1, s2 = _paired_suffix_sets(df, tag)
    if not s1 and not s2:
        return

    if s1 != s2:
        missing_in_2 = sorted(s1 - s2)
        missing_in_1 = sorted(s2 - s1)
        msg = (
            f"Paired columns for feature '{tag}' are asymmetric: "
            f"missing_in_input2={len(missing_in_2)} "
            f"missing_in_input1={len(missing_in_1)}"
        )
        if missing_in_2:
            msg += f"; examples_missing_in_input2={missing_in_2[:5]}"
        if missing_in_1:
            msg += f"; examples_missing_in_input1={missing_in_1[:5]}"
        if strict:
            raise RuntimeError(msg)
        log.warning(msg)


def _make_diff_table(df: pd.DataFrame, *, tag: Optional[str] = None, strict: bool = False) -> pd.DataFrame:
    diff_data: Dict[str, pd.Series] = {}

    if tag is not None:
        _validate_paired_feature_columns(df, tag, strict=strict)
        scan_cols = [c for c in df.columns if c.startswith(f"{tag}.input1.")]
    else:
        scan_cols = [c for c in df.columns if ".input1." in c]

    for c in scan_cols:
        if c == "seq_id":
            continue

        c2 = c.replace(".input1.", ".input2.", 1)
        if c2 not in df.columns:
            continue

        left = pd.to_numeric(df[c], errors="coerce")
        right = pd.to_numeric(df[c2], errors="coerce")

        if left.notna().any() or right.notna().any():
            diff_col = c.replace(".input1.", ".diff.", 1)
            diff_data[diff_col] = right - left

    if not diff_data:
        return pd.DataFrame({"seq_id": df["seq_id"]})

    ordered_cols = ["seq_id"] + sorted(diff_data.keys())
    out = pd.DataFrame({"seq_id": df["seq_id"], **diff_data})
    return out.loc[:, ordered_cols]

def _collect_diff_pairs(
    df: pd.DataFrame,
    *,
    tag: Optional[str] = None,
    strict: bool = False,
) -> list[tuple[str, str, str]]:
    pairs: list[tuple[str, str, str]] = []

    if tag is not None:
        _validate_paired_feature_columns(df, tag, strict=strict)
        scan_cols = [c for c in df.columns if c.startswith(f"{tag}.input1.")]
    else:
        scan_cols = [c for c in df.columns if ".input1." in c]

    for c1 in scan_cols:
        if c1 == "seq_id":
            continue
        c2 = c1.replace(".input1.", ".input2.", 1)
        if c2 not in df.columns:
            continue
        diff_col = c1.replace(".input1.", ".diff.", 1)
        pairs.append((c1, c2, diff_col))

    pairs.sort(key=lambda x: x[2])
    return pairs


def _write_diff_table_chunked(
    df: pd.DataFrame,
    out_path: Path,
    *,
    tag: Optional[str] = None,
    strict: bool = False,
    row_batch_size: int = SEQFEAT_DIFF_ROW_BATCH_SIZE,
    max_cells_per_batch: int = SEQFEAT_DIFF_MAX_CELLS_PER_BATCH,
) -> bool:
    """
    Write paired diff TSV without materializing the full diff dataframe.

    This implementation saves both memory and time by computing a row batch as
    a numeric matrix:

        diff = input2_matrix - input1_matrix

    instead of assigning thousands of diff columns one by one.

    Returns True if a diff table was written, False if no diff columns existed.
    """
    pairs = _collect_diff_pairs(df, tag=tag, strict=strict)
    if not pairs:
        return False

    out_path.parent.mkdir(parents=True, exist_ok=True)
    final_out_path = Path(out_path)
    tmp_out_path = final_out_path.with_name(final_out_path.name + ".tmp")
    tmp_out_path.unlink(missing_ok=True)

    left_cols = [c1 for c1, _, _ in pairs]
    right_cols = [c2 for _, c2, _ in pairs]
    diff_cols = [diff_col for _, _, diff_col in pairs]

    n_pairs = len(pairs)
    adaptive_row_batch_size = max(
        1,
        min(int(row_batch_size), int(max_cells_per_batch) // max(1, n_pairs)),
    )

    if adaptive_row_batch_size != row_batch_size:
        log.info(
            "Adjusted diff row_batch_size from %s to %s for %s diff columns using max_cells_per_batch=%s",
            row_batch_size,
            adaptive_row_batch_size,
            n_pairs,
            max_cells_per_batch,
        )

    header = ["seq_id"] + diff_cols

    with open(tmp_out_path, "w", encoding="utf-8", newline="") as fh:
        fh.write("\t".join(header) + "\n")

        n = len(df)
        for start in range(0, n, adaptive_row_batch_size):
            end = min(start + adaptive_row_batch_size, n)
            row_index = df.index[start:end]

            seq_ids = df.loc[row_index, "seq_id"].to_numpy()

            left = (
                df.loc[row_index, left_cols]
                .apply(pd.to_numeric, errors="coerce")
                .to_numpy(dtype=np.float32, copy=True)
            )
            right = (
                df.loc[row_index, right_cols]
                .apply(pd.to_numeric, errors="coerce")
                .to_numpy(dtype=np.float32, copy=True)
            )

            diff_values = right - left

            chunk = pd.DataFrame(diff_values, columns=diff_cols)
            chunk.insert(0, "seq_id", seq_ids)
            chunk.to_csv(
                fh,
                sep="\t",
                index=False,
                header=False,
                na_rep="",
            )

            del left, right, diff_values, chunk

    _atomic_replace(tmp_out_path, final_out_path)
    return True


def _downcast_feature_table(df: pd.DataFrame) -> pd.DataFrame:
    """
    Reduce final feature-table memory before deterministic sorting and writing.

    seq_id is preserved unchanged. Numeric columns are downcast where possible.
    Object columns are converted only if conversion preserves all non-missing values.
    """
    for c in df.columns:
        if c == "seq_id":
            continue

        s = df[c]

        if pd.api.types.is_float_dtype(s):
            df[c] = pd.to_numeric(s, downcast="float")
            continue

        if pd.api.types.is_integer_dtype(s):
            df[c] = pd.to_numeric(s, downcast="integer")
            continue

        if pd.api.types.is_object_dtype(s):
            converted = pd.to_numeric(s, errors="coerce", downcast="float")
            if s.notna().sum() == converted.notna().sum():
                df[c] = converted

    return df


def _align_paired_wide_feature_columns(
    df: pd.DataFrame,
    tag: str,
    *,
    fill_value: float = 0.0,
) -> pd.DataFrame:
    """
    For wide paired feature families like fimo_sig, ensure input1/input2 have the same
    suffix set by adding missing columns and filling them with fill_value.

    This is within-run alignment. Cross-run/global consistency is handled separately
    by schema expansion from fixed assets such as motif DBs.
    """
    s1, s2 = _paired_suffix_sets(df, tag)
    if not s1 and not s2:
        return df

    expected: list[str] = []
    for suf in sorted(s1 | s2):
        expected.append(f"{tag}.input1.{suf}")
        expected.append(f"{tag}.input2.{suf}")

    return _add_missing_schema_columns(df, expected, fill_value=fill_value)


def _write_schema_manifest(path: Path, columns: list[str]) -> None:
    """Write a simple 1-based column-index schema manifest atomically."""
    df = pd.DataFrame(
        {
            "column_index_1based": range(1, len(columns) + 1),
            "column": columns,
        }
    )
    _atomic_to_csv(df, path, sep="\t", index=False)



# -------------------------------
# top-level per-feature tables
# -------------------------------
def _write_top_level_feature_tables(
    outdir: Path,
    prefix: str,
    merged_features: pd.DataFrame,
    *,
    strict: bool = False,
) -> None:
    def _write_one(tag: str) -> None:
        cols = ["seq_id"] + [c for c in merged_features.columns if c.startswith(f"{tag}.")]
        if len(cols) <= 1:
            log.info("No %s.* columns found; skipping %s_%s.tsv", tag, prefix, tag)
            return

        df = merged_features.loc[:, cols].copy()

        # Wide FIMO significant-hit tables are naturally asymmetric across paired inputs.
        # Align missing paired columns before writing side tables / diffs.
        if tag == "fimo_sig":
            df = _align_paired_wide_feature_columns(df, "fimo_sig", fill_value=0.0)

        if tag == "kmer":
            k = None
            if "kmer.k" in df.columns and len(df) > 0:
                try:
                    k = int(df["kmer.k"].iloc[0])
                except Exception:
                    k = None
            out_path = outdir / (f"{prefix}_kmer.k{k}.tsv" if k is not None else f"{prefix}_kmer.tsv")
        else:
            out_path = outdir / f"{prefix}_{tag}.tsv"

        _atomic_to_csv(df, out_path, sep="\t", index=False)
        log.info("Wrote top-level %s table: %s", tag, out_path)

        side1_cols = ["seq_id"] + [c for c in df.columns if c.startswith(f"{tag}.input1.")]
        side2_cols = ["seq_id"] + [c for c in df.columns if c.startswith(f"{tag}.input2.")]

        has_side1 = len(side1_cols) > 1
        has_side2 = len(side2_cols) > 1

        if has_side1:
            df1 = df.loc[:, side1_cols].copy()
            out1 = outdir / f"{prefix}_{tag}.input1.tsv"
            _atomic_to_csv(df1, out1, sep="\t", index=False)
            log.info("Wrote top-level %s input1 table: %s", tag, out1)

        if has_side2:
            df2 = df.loc[:, side2_cols].copy()
            out2 = outdir / f"{prefix}_{tag}.input2.tsv"
            _atomic_to_csv(df2, out2, sep="\t", index=False)
            log.info("Wrote top-level %s input2 table: %s", tag, out2)

        if has_side1 and has_side2:
            # For fimo_sig we already aligned columns above, so do not enforce strict symmetry.
            outd = outdir / f"{prefix}_{tag}.diff.tsv"
            wrote_diff = _write_diff_table_chunked(
                df,
                outd,
                tag=tag,
                strict=(False if tag == "fimo_sig" else strict),
                row_batch_size=SEQFEAT_DIFF_ROW_BATCH_SIZE,
                max_cells_per_batch=SEQFEAT_DIFF_MAX_CELLS_PER_BATCH,
            )
            if wrote_diff:
                log.info("Wrote top-level %s diff table: %s", tag, outd)

    _write_one("polyrun")
    _write_one("gc")
    _write_one("kmer")
    _write_one("dnashape")
    _write_one("deepbind")
    _write_one("deepsea")
    _write_one("fimo")
    _write_one("fimo_sig")


# -----------------------------
# Resource profile / merge helpers
# -----------------------------
def _parse_simple_resource_profile_yaml(path: Path) -> Dict[str, Any]:
    """Tiny fallback parser for the simple SeqFeat resource-profile YAML shape."""
    root: Dict[str, Any] = {}
    section: Optional[str] = None
    feature: Optional[str] = None

    def _coerce(v: str) -> Any:
        v = v.strip().strip('"').strip("'")
        if v.lower() in {"true", "false"}:
            return v.lower() == "true"
        try:
            return int(v)
        except Exception:
            return v

    for raw in path.read_text().splitlines():
        line = raw.split("#", 1)[0].rstrip()
        if not line.strip():
            continue
        indent = len(line) - len(line.lstrip(" "))
        text = line.strip()
        if indent == 0 and text.endswith(":"):
            section = text[:-1]
            root.setdefault(section, {})
            feature = None
        elif indent == 2 and section == "features" and text.endswith(":"):
            feature = text[:-1]
            root.setdefault("features", {}).setdefault(feature, {})
        elif indent >= 4 and section == "features" and feature and ":" in text:
            k, v = text.split(":", 1)
            root["features"][feature][k.strip()] = _coerce(v)
        elif indent == 2 and section and ":" in text:
            k, v = text.split(":", 1)
            root.setdefault(section, {})[k.strip()] = _coerce(v)
    return root


def _load_resource_profile(path_like: Any) -> Dict[str, Any]:
    if not path_like:
        return {}
    path = Path(path_like)
    if not path.exists():
        raise FileNotFoundError(f"Resource profile not found: {path}")
    if path.suffix.lower() == ".json":
        return json.loads(path.read_text())
    try:
        import yaml  # type: ignore
        data = yaml.safe_load(path.read_text())
        return data or {}
    except Exception:
        return _parse_simple_resource_profile_yaml(path)


def _resource_profile_data(config: Config) -> Dict[str, Any]:
    data = getattr(config, "resource_profile_data", None)
    if data:
        return dict(data)
    path = getattr(config, "resource_profile", None)
    if path:
        data = _load_resource_profile(path)
        try:
            object.__setattr__(config, "resource_profile_data", data)
        except Exception:
            pass
        return data
    return {}


def _feature_resource(config: Config, feature_name: str) -> Dict[str, Any]:
    profile = _resource_profile_data(config)
    feats = profile.get("features", {}) if isinstance(profile, dict) else {}
    if not isinstance(feats, dict):
        return {}
    aliases = [feature_name, str(feature_name).lower()]
    if str(feature_name).lower() == "deepsea":
        aliases.extend(["sei_local", "deepsea_sei_local"])
    for key in aliases:
        val = feats.get(key)
        if isinstance(val, dict):
            return dict(val)
    return {}


def _feature_resource_int(config: Config, feature_name: str, key: str, default: int) -> int:
    val = _feature_resource(config, feature_name).get(key, default)
    try:
        return int(val)
    except Exception:
        return int(default)


def _feature_chunk_size(config: Config, feature_name: str, default: int) -> int:
    """Return the effective chunk size for one feature.

    Feature-specific resource profiles may define `chunk_size`. If absent or
    invalid, fall back to the CLI/global chunk size. This helper is used by the
    independent per-feature chunk grid.
    """
    return _feature_resource_int(config, feature_name, "chunk_size", default)


def _slurm_split_args(arg_string: Optional[str]) -> List[str]:
    """Safely split an sbatch-argument string into tokens."""
    return shlex.split(str(arg_string)) if arg_string else []


_SLURM_CORE_FLAG_ALIASES = {
    "cpus": {"--cpus-per-task", "-c"},
    "mem": {"--mem"},
    "time": {"--time", "-t"},
}


def _slurm_token_base(tok: str) -> str:
    """Return the option part of an sbatch token, stripping '=value' if present."""
    return tok.split("=", 1)[0]


def _slurm_tokens_have_any(tokens: List[str], aliases: set[str]) -> bool:
    """Return True if tokens include one of the given Slurm option aliases."""
    return any(_slurm_token_base(tok) in aliases for tok in tokens)


def _slurm_remove_options(tokens: List[str], aliases: set[str]) -> List[str]:
    """Remove option tokens and their separated value tokens for the given aliases.

    Handles both '--mem=8G' and '--mem 8G' forms. This is intentionally small
    and conservative for resource flags that always take one value.
    """
    out: List[str] = []
    skip_next = False
    for tok in tokens:
        if skip_next:
            skip_next = False
            continue
        base = _slurm_token_base(tok)
        if base in aliases:
            if "=" not in tok:
                skip_next = True
            continue
        out.append(tok)
    return out


def _slurm_join_args(tokens: List[str]) -> Optional[str]:
    return " ".join(shlex.quote(str(t)) for t in tokens) if tokens else None


def _compose_sbatch_args(
    *,
    global_args: Optional[str] = None,
    explicit_args: Optional[str] = None,
    cpus: Any = None,
    mem: Any = None,
    time_val: Any = None,
) -> Optional[str]:
    """Compose effective sbatch args with clear precedence.

    Precedence for core resource flags is:
      1. explicit feature/merge sbatch_args, if it names the core flag;
      2. structured resource-profile fields: child_cpus/child_mem/child_time
         or merge_cpus/merge_mem/merge_time;
      3. global --slurm-sbatch-args.

    Non-core flags from global and explicit arguments are preserved. This fixes
    the previous behavior where setting `sbatch_args` caused structured fields
    such as child_mem and child_cpus to be silently ignored.
    """
    global_tokens = _slurm_split_args(global_args)
    explicit_tokens = _slurm_split_args(explicit_args)

    structured = {
        "cpus": cpus,
        "mem": mem,
        "time": time_val,
    }

    tokens = list(global_tokens)

    # For each core resource, remove lower-precedence global values when either
    # a structured value or explicit override is present.
    for key, aliases in _SLURM_CORE_FLAG_ALIASES.items():
        has_explicit = _slurm_tokens_have_any(explicit_tokens, aliases)
        has_structured = structured.get(key) not in (None, "")
        if has_explicit or has_structured:
            tokens = _slurm_remove_options(tokens, aliases)

    # Add structured core values unless explicit args already provide them.
    if cpus not in (None, "") and not _slurm_tokens_have_any(explicit_tokens, _SLURM_CORE_FLAG_ALIASES["cpus"]):
        tokens += ["--cpus-per-task", str(cpus)]
    if mem not in (None, "") and not _slurm_tokens_have_any(explicit_tokens, _SLURM_CORE_FLAG_ALIASES["mem"]):
        tokens += ["--mem", str(mem)]
    if time_val not in (None, "") and not _slurm_tokens_have_any(explicit_tokens, _SLURM_CORE_FLAG_ALIASES["time"]):
        tokens += ["--time", str(time_val)]

    # Explicit args are appended last so explicit non-core values are retained,
    # and explicit core flags override structured fields by omission above.
    tokens += explicit_tokens
    return _slurm_join_args(tokens)


def _feature_sbatch_args(config: Config, feature_name: str) -> Optional[str]:
    """Return effective child-job sbatch args for one feature.

    Resource-profile structured fields are now combined with sbatch_args instead
    of being ignored when sbatch_args is set. Explicit sbatch_args can still
    override --cpus-per-task, --mem, or --time by naming those flags directly.
    """
    res = _feature_resource(config, feature_name)
    explicit = res.get("sbatch_args") or res.get("child_sbatch_args")
    cpus = res.get("child_cpus", res.get("cpus"))
    mem = res.get("child_mem", res.get("mem"))
    time_val = res.get("child_time", res.get("time"))
    return _compose_sbatch_args(
        global_args=getattr(config, "slurm_sbatch_args", None),
        explicit_args=str(explicit) if explicit else None,
        cpus=cpus,
        mem=mem,
        time_val=time_val,
    )


def _merge_sbatch_args(config: Config, feature_names: Optional[List[str]] = None) -> Optional[str]:
    explicit = getattr(config, "merge_sbatch_args", None)
    cpus = None
    mem = None
    time_val = None
    explicit_from_profile = None
    for feat in feature_names or []:
        res = _feature_resource(config, feat)
        cpus = res.get("merge_cpus", cpus)
        mem = res.get("merge_mem", mem)
        time_val = res.get("merge_time", time_val)
        explicit_from_profile = res.get("merge_sbatch_args", explicit_from_profile)

    return _compose_sbatch_args(
        global_args=getattr(config, "slurm_sbatch_args", None),
        explicit_args=str(explicit or explicit_from_profile) if (explicit or explicit_from_profile) else None,
        cpus=cpus,
        mem=mem,
        time_val=time_val,
    )


def _effective_slurm_resources(config: Config, feature_names: Optional[List[str]] = None) -> Dict[str, Any]:
    """Build an auditable summary of effective feature/merge Slurm resources."""
    profile = _resource_profile_data(config)
    feature_names = list(feature_names or [])
    out: Dict[str, Any] = {
        "resource_profile_path": str(getattr(config, "resource_profile", None)) if getattr(config, "resource_profile", None) else None,
        "global_sbatch_args": getattr(config, "slurm_sbatch_args", None),
        "features": {},
        "merge": {
            "merge_sbatch_args_raw": getattr(config, "merge_sbatch_args", None),
            "sbatch_args_effective": _merge_sbatch_args(config, feature_names),
        },
    }

    for feat in feature_names:
        res = _feature_resource(config, feat)
        out["features"][feat] = {
            "resource_profile_entry": res,
            "chunk_size": res.get("chunk_size"),
            "max_inflight": res.get("max_inflight"),
            "child_cpus": res.get("child_cpus", res.get("cpus")),
            "child_mem": res.get("child_mem", res.get("mem")),
            "child_time": res.get("child_time", res.get("time")),
            "sbatch_args_raw": res.get("sbatch_args") or res.get("child_sbatch_args"),
            "sbatch_args_effective": _feature_sbatch_args(config, feat),
            "merge_cpus": res.get("merge_cpus"),
            "merge_mem": res.get("merge_mem"),
            "merge_time": res.get("merge_time"),
            "merge_sbatch_args_raw": res.get("merge_sbatch_args"),
        }

    # Keep the raw loaded profile available close to the effective values.
    out["resource_profile_loaded"] = profile
    return out


def _write_slurm_merge_config(config: Config, outdir: Path) -> Path:
    cfg = asdict(config)
    if config.input1 and detect_format(config.input1) == "vcf_tsv":
        cfg["mode"] = "single"
    cfg["merge_only"] = True
    cfg["no_final_merge"] = False
    cfg["submit_merge_job"] = False
    cfg["executor"] = "serial"
    cfg["chunk_id"] = None
    cfg["resource_profile"] = str(cfg["resource_profile"]) if cfg.get("resource_profile") else None
    cfg_path = outdir / ".out" / "merge" / f"{config.prefix}.merge_config.json"
    cfg_path.parent.mkdir(parents=True, exist_ok=True)
    cfg_path.write_text(json.dumps(cfg, indent=2, default=str) + "\n")
    return cfg_path


def _build_slurm_merge_wrap_cmd(cfg_path: Path, repo_root: Path) -> str:
    return """\
set -euo pipefail
cd {repo_root}
python - <<'PY'
import json
from pathlib import Path
from seqfeat.model_types import Config
from seqfeat.pipeline import run_pipeline
cfg_path = Path({cfg_path!r})
raw = json.loads(cfg_path.read_text())
for k in ["input1", "input2", "outdir", "dummy_outdir", "asset_dir", "log_file", "resource_profile"]:
    if raw.get(k) is not None:
        raw[k] = Path(raw[k])
cfg = Config(**raw)
raise SystemExit(run_pipeline(cfg))
PY
""".format(repo_root=shlex.quote(str(repo_root)), cfg_path=str(cfg_path))


def _submit_slurm_merge_job(
    config: Config,
    outdir: Path,
    feature_names: List[str],
    *,
    dependency_job_id: Optional[str] = None,
) -> str:
    repo_root = Path(__file__).resolve().parents[1]
    cfg_path = _write_slurm_merge_config(config, outdir)
    merge_dir = outdir / "slurm" / "merge"
    merge_dir.mkdir(parents=True, exist_ok=True)
    # Use Slurm %j token so repeated merge attempts do not overwrite logs.
    stdout_path = merge_dir / f"{config.prefix}.merge.%j.out"
    stderr_path = merge_dir / f"{config.prefix}.merge.%j.err"
    job_name = f"seqfeat_{config.prefix}_merge"
    wrapped_cmd = _build_slurm_merge_wrap_cmd(cfg_path.resolve(), repo_root=repo_root)
    extra_args = _merge_sbatch_args(config, feature_names)
    if dependency_job_id:
        dep = f"--dependency=afterok:{dependency_job_id} --kill-on-invalid-dep=yes"
        extra_args = f"{extra_args} {dep}" if extra_args else dep
    return _submit_sbatch(
        wrapped_cmd=wrapped_cmd,
        job_name=job_name,
        stdout_path=stdout_path,
        stderr_path=stderr_path,
        extra_args=extra_args,
        workdir=repo_root,
    )


def _fimo_postprocess_sbatch_args(config: Config) -> Optional[str]:
    """Return sbatch args for one independent FIMO-sig postprocess job.

    Resource-profile keys under ``fimo`` may override the normal FIMO child
    resources with:
      postprocess_cpus, postprocess_mem, postprocess_time,
      postprocess_partition, postprocess_sbatch_args.
    Missing values fall back to conservative postprocess defaults and then to
    the feature's existing partition/max_inflight settings.
    """
    res = _feature_resource(config, "fimo")
    cpus = res.get("postprocess_cpus", 1)
    mem = res.get("postprocess_mem", "8G")
    time_val = res.get("postprocess_time", "02:00:00")
    explicit = res.get("postprocess_sbatch_args")
    args = _compose_sbatch_args(
        global_args=getattr(config, "slurm_sbatch_args", None),
        explicit_args=str(explicit) if explicit else None,
        cpus=cpus,
        mem=mem,
        time_val=time_val,
    )
    tokens = _slurm_split_args(args)
    if not any(_slurm_token_base(t) in {"--partition", "-p"} for t in tokens):
        partition = res.get("postprocess_partition", res.get("partition"))
        if partition:
            tokens += ["--partition", str(partition)]
    return _slurm_join_args(tokens)


def _write_fimo_postprocess_manifest(
    *,
    config: Config,
    outdir: Path,
    fimo_chunks: List[Dict[str, Any]],
    motif_dbs: List[str],
    expected_motifs_by_db: Dict[str, list[tuple[str, str]]],
) -> Path:
    manifest = {
        "version": 1,
        "prefix": config.prefix,
        "mode": config.mode,
        "outdir": str(outdir.resolve()),
        "fimo_q_cutoff": float(getattr(config, "fimo_q_cutoff", FIMO_QVALUE_CUTOFF_DEFAULT)),
        "motif_dbs": list(motif_dbs),
        "expected_motifs_by_db": {
            db: [[a, b] for a, b in expected_motifs_by_db.get(db, [])]
            for db in motif_dbs
        },
        "chunks": [
            {
                "chunk_id": int(ch["chunk_id"]),
                "dir": str(Path(ch["dir"]).resolve()),
                "row_start": int(ch["row_start"]),
                "row_end": int(ch["row_end"]),
            }
            for ch in fimo_chunks
        ],
    }
    path = outdir / ".out" / "fimo_sig_by_db" / f"{config.prefix}.fimo_postprocess_manifest.json"
    path.parent.mkdir(parents=True, exist_ok=True)
    _write_json(path, manifest)
    return path


def _fimo_sig_expected_paths(
    *,
    config: Config,
    outdir: Path,
    fimo_chunks: List[Dict[str, Any]],
    motif_dbs: List[str],
) -> List[Path]:
    sides = ["input1", "input2"] if config.mode == "paired" else ["input1"]
    paths: List[Path] = []
    for ch in fimo_chunks:
        cid = int(ch["chunk_id"])
        for db in motif_dbs:
            db_alias = _alias_db(db)
            for side in sides:
                paths.append(
                    outdir / ".out" / "fimo_sig_by_db"
                    / f"{config.prefix}.fimo_{db_alias}_sig_hits_score.{side}.chunk_{cid:04d}.tsv"
                )
    return paths


def _submit_fimo_postprocess_jobs(
    *,
    config: Config,
    outdir: Path,
    fimo_chunks: List[Dict[str, Any]],
    motif_dbs: List[str],
    expected_motifs_by_db: Dict[str, list[tuple[str, str]]],
) -> List[tuple[int, str]]:
    """Submit one independent Slurm job per FIMO chunk.

    Each job processes all motif databases/sides for exactly one chunk.  Existing
    complete per-chunk outputs are skipped.  The caller can make the final merge
    depend on every returned job id using one afterok dependency list.
    """
    if not fimo_chunks or not motif_dbs:
        return []

    manifest = _write_fimo_postprocess_manifest(
        config=config,
        outdir=outdir,
        fimo_chunks=fimo_chunks,
        motif_dbs=motif_dbs,
        expected_motifs_by_db=expected_motifs_by_db,
    )
    repo_root = Path(__file__).resolve().parents[1]
    pyexe = Path(sys.executable).resolve()
    slurm_dir = outdir / "slurm" / "fimo_postprocess"
    slurm_dir.mkdir(parents=True, exist_ok=True)
    base_args = _fimo_postprocess_sbatch_args(config)
    sides = ["input1", "input2"] if config.mode == "paired" else ["input1"]

    submitted: List[tuple[int, str]] = []
    for ch in fimo_chunks:
        cid = int(ch["chunk_id"])
        expected_for_chunk: List[Path] = []
        for db in motif_dbs:
            db_alias = _alias_db(db)
            for side in sides:
                expected_for_chunk.append(
                    outdir / ".out" / "fimo_sig_by_db"
                    / f"{config.prefix}.fimo_{db_alias}_sig_hits_score.{side}.chunk_{cid:04d}.tsv"
                )
        if expected_for_chunk and all(x.exists() and x.stat().st_size > 0 for x in expected_for_chunk):
            log.info("FIMO-sig chunk %04d already complete; skipping postprocess job.", cid)
            continue

        wrapped_cmd = (
            "set -euo pipefail\n"
            f"cd {shlex.quote(str(repo_root))}\n"
            f"{shlex.quote(str(pyexe))} -m seqfeat.fimo_postprocess "
            f"--manifest {shlex.quote(str(manifest.resolve()))} "
            f"--chunk-id {cid}\n"
        )
        stdout_path = slurm_dir / f"{config.prefix}.fimo_postprocess.chunk_{cid:04d}.%j.out"
        stderr_path = slurm_dir / f"{config.prefix}.fimo_postprocess.chunk_{cid:04d}.%j.err"
        job_id = _submit_sbatch(
            wrapped_cmd=wrapped_cmd,
            job_name=f"seqfeat_{config.prefix}_fimo_sig_c{cid:04d}",
            stdout_path=stdout_path,
            stderr_path=stderr_path,
            extra_args=base_args,
            workdir=repo_root,
        )
        submitted.append((cid, job_id))
    return submitted

# -----------------------------
# Slurm helpers
# -----------------------------
def _submit_sbatch(
    *,
    wrapped_cmd: str,
    job_name: str,
    stdout_path: Path,
    stderr_path: Path,
    extra_args: Optional[str],
    workdir: Optional[Path] = None,
    defer_on_qos: bool = False,
) -> str:
    stdout_path = stdout_path.resolve()
    stderr_path = stderr_path.resolve()
    if workdir is not None:
        workdir = workdir.resolve()

    extra_tokens = shlex.split(extra_args) if extra_args else []
    has_output = any(tok == "--output" or tok.startswith("--output=") for tok in extra_tokens)
    has_error = any(tok == "--error" or tok.startswith("--error=") for tok in extra_tokens)

    sbatch_cmd = [
        "sbatch",
        "--job-name",
        job_name,
    ]

    if workdir is not None:
        sbatch_cmd.extend(["--chdir", str(workdir)])

    if not has_output:
        sbatch_cmd.extend(["--output", str(stdout_path)])
    if not has_error:
        sbatch_cmd.extend(["--error", str(stderr_path)])

    if extra_tokens:
        sbatch_cmd.extend(extra_tokens)

    sbatch_cmd.extend(["--wrap", wrapped_cmd])

    owner = current_lifecycle()
    # Feature scheduling owns its cooldown, so polling is never blocked by
    # submission backpressure. Separate finalize submissions may wait here.
    gate = None if defer_on_qos else SubmissionBackpressure(BackpressureSettings.from_env())
    while True:
        try:
            return owner.submit(sbatch_cmd, job_name=job_name)
        except FileNotFoundError as e:
            raise RuntimeError("sbatch not found on PATH. Submit from a host environment with Slurm client tools.") from e
        except subprocess.CalledProcessError as e:
            owner._check_signal()
            message = f"sbatch failed with returncode={e.returncode} stdout={e.stdout!r} stderr={e.stderr!r}"
            # A retained intent means an uncertain acknowledgement (including
            # interruption). Never retry such a submission automatically.
            if owner.data["intent"] is not None or not is_qos_submit_rejection(e):
                raise RuntimeError(message) from e
            rejected = SubmissionDeferred(message)
            if defer_on_qos:
                raise rejected from e
            delay = gate.defer(rejected)
            log.warning("SLURM_SUBMIT_DEFER job=%s delay=%.1fs reason=%s", job_name, delay, message)
            time.sleep(delay)



def _slurm_job_status(job_id: str) -> tuple[Optional[str], Optional[str], bool]:
    """
    Returns (state, exit_code, is_terminal).
    """
    try:
        res = subprocess.run(
            ["sacct", "-j", str(job_id), "-X", "--format=State,ExitCode", "-n", "-P"],
            check=False,
            capture_output=True,
            text=True,
        )
        if res.returncode == 0:
            for line in res.stdout.splitlines():
                line = line.strip()
                if not line:
                    continue
                parts = line.split("|")
                state = parts[0].strip() if len(parts) > 0 else ""
                exit_code = parts[1].strip() if len(parts) > 1 else None
                state_base = state.split()[0].split("+")[0] if state else ""
                if state_base:
                    return state_base, exit_code, state_base in SLURM_TERMINAL_STATES
    except FileNotFoundError:
        pass

    try:
        res = subprocess.run(
            ["squeue", "-j", str(job_id), "-h", "-o", "%T"],
            check=False,
            capture_output=True,
            text=True,
        )
        if res.returncode == 0:
            state = res.stdout.strip()
            if state:
                state_base = state.split()[0].split("+")[0]
                return state_base, None, state_base in SLURM_TERMINAL_STATES
    except FileNotFoundError:
        pass

    return None, None, False


def _slurm_job_accounting(job_id: str) -> Dict[str, Any]:
    """Return selected sacct accounting fields for a Slurm job.

    This is best-effort: if sacct is unavailable or the job has not propagated
    to accounting yet, an empty dict is returned. Values are kept as strings so
    they can be written directly to chunk_status.tsv.
    """
    fields = [
        "State",
        "ExitCode",
        "Elapsed",
        "MaxRSS",
        "ReqMem",
        "AllocCPUS",
        "TotalCPU",
        "NNodes",
        "NodeList%80",
    ]
    keys = [
        "state",
        "exit_code",
        "elapsed",
        "maxrss",
        "reqmem",
        "alloccpus",
        "totalcpu",
        "nnodes",
        "nodelist",
    ]
    try:
        res = subprocess.run(
            ["sacct", "-j", str(job_id), "-X", f"--format={','.join(fields)}", "-n", "-P"],
            check=False,
            capture_output=True,
            text=True,
        )
    except FileNotFoundError:
        return {}

    if res.returncode != 0:
        return {}

    for line in res.stdout.splitlines():
        line = line.strip()
        if not line:
            continue
        parts = line.split("|")
        out = {k: (parts[i].strip() if i < len(parts) else "") for i, k in enumerate(keys)}
        # Normalize state to the same base state used elsewhere.
        if out.get("state"):
            out["state"] = out["state"].split()[0].split("+")[0]
        return out
    return {}


def _make_slurm_child_cfg_path(cdir: Path, chunk_prefix: str) -> Path:
    return cdir / f"{chunk_prefix}.slurm_config.json"


def _write_slurm_child_config(
    *,
    config: Config,
    cid: int,
    feat_name: str,
    task_outdir: Path,
    task_prefix: str,
    chunk_fasta1: Optional[Path],
    chunk_fasta2: Optional[Path],
    dnashape_eligible: bool,
    motif_db_paths: Optional[list[Path]] = None,
    deepbind_assets: Optional[dict] = None,
) -> Path:
    child_cfg = asdict(config)
    child_cfg["features"] = [feat_name]
    if feat_name == "fimo":
        if not motif_db_paths:
            raise RuntimeError("FIMO child requires parent-resolved motif DB paths")
        child_cfg["_slurm_child_motif_db_paths"] = [str(p) for p in motif_db_paths]
    else:
        child_cfg["motif_db"] = None
    if feat_name == "deepbind":
        if deepbind_assets is None:
            raise RuntimeError(
                "DeepBind child requires parent-resolved assets"
            )
        child_cfg["_slurm_child_deepbind_assets"] = deepbind_assets

    child_cfg["outdir"] = str(task_outdir)
    child_cfg["prefix"] = task_prefix
    child_cfg["executor"] = "serial"
    child_cfg["jobs"] = 1
    child_cfg["dryrun"] = False

    # The child must read the feature-specific chunk FASTA, not the original
    # full-size parent input. Also disable child-level ID sanitization so the
    # global seq_id values created by the parent are preserved across chunks.
    # Without this, the child can overwrite the chunk FASTA with the full input
    # and/or create duplicate seq0..seqN IDs in every chunk.
    if chunk_fasta1 is not None:
        child_cfg["input1"] = str(chunk_fasta1)
    if chunk_fasta2 is not None:
        child_cfg["input2"] = str(chunk_fasta2)
    child_cfg["sanitize"] = False

    # Prevent the child from recursively re-entering chunk orchestration.
    child_cfg["chunk_size"] = None
    child_cfg["chunk_id"] = None
    child_cfg["slurm_max_jobs"] = 1

    # Private payload consumed by run_pipeline(..., _slurm_child_payload=...).
    child_cfg["_slurm_child"] = True
    child_cfg["_slurm_child_cid"] = cid
    child_cfg["_slurm_child_feature"] = feat_name
    child_cfg["_slurm_child_fasta1"] = str(chunk_fasta1) if chunk_fasta1 else None
    child_cfg["_slurm_child_fasta2"] = str(chunk_fasta2) if chunk_fasta2 else None
    child_cfg["_slurm_child_dnashape_eligible"] = bool(dnashape_eligible)

    if "log_file" in child_cfg:
        child_cfg["log_file"] = str(task_outdir / f"{task_prefix}.progress.log")

    cfg_path = task_outdir / f"{task_prefix}.slurm_config.json"
    _write_json(cfg_path, child_cfg)
    return cfg_path


def _build_slurm_child_wrap_cmd(cfg_path: Path, repo_root: Path) -> str:
    cfg_path = cfg_path.resolve()
    repo_root = repo_root.resolve()
    pyexe = Path(sys.executable).resolve()

    py_code = """
import json
import os
import sys
import time
from pathlib import Path

repo_root = Path({repo_root!r})
cfg_path = Path({cfg_path!r})

required = [
    repo_root / "seqfeat" / "pipeline.py",
    repo_root / "seqfeat" / "model_types.py",
    cfg_path,
]

# ------------------------------------------------------------
# Shared-filesystem preflight
#
# Individual compute nodes can occasionally see a transiently
# unavailable /projectsp mount.  Do not immediately kill an
# entire large SeqFeat run because of a few-second filesystem
# visibility glitch.
#
# Check every 10 seconds for up to 120 seconds.
# EX_TEMPFAIL (75) tells the parent this is retryable.
# ------------------------------------------------------------
for attempt in range(1, 13):
    missing = [
        str(p)
        for p in required
        if not (p.exists() and os.access(p, os.R_OK))
    ]

    if not missing:
        break

    print(
        f"[WARN] SeqFeat shared-filesystem preflight {{attempt}}/12: "
        f"unavailable={{missing}}; retrying in 10 s",
        file=sys.stderr,
        flush=True,
    )

    time.sleep(10)

else:
    print(
        "[ERROR] SEQFEAT TRANSIENT SHARED FILESYSTEM "
        "PREFLIGHT FAILED: "
        + ", ".join(missing),
        file=sys.stderr,
        flush=True,
    )
    raise SystemExit(75)


sys.path.insert(0, str(repo_root))

# The mount can theoretically disappear in the tiny interval
# between the preflight and Python import, so protect import too.
try:
    from seqfeat.model_types import Config
    from seqfeat.pipeline import run_pipeline

except (FileNotFoundError, OSError) as e:
    print(
        f"[ERROR] SEQFEAT TRANSIENT SHARED FILESYSTEM "
        f"IMPORT FAILED: {{e}}",
        file=sys.stderr,
        flush=True,
    )
    raise SystemExit(75)


# Retain a short retry around the generated child JSON as well.
raw = None
last_err = None

for attempt in range(1, 31):
    try:
        with cfg_path.open("r", encoding="utf-8") as fh:
            raw = json.load(fh)
        break

    except (FileNotFoundError, OSError) as e:
        last_err = e
        time.sleep(1)

if raw is None:
    print(
        f"[ERROR] SEQFEAT TRANSIENT SHARED FILESYSTEM "
        f"CONFIG READ FAILED: {{cfg_path}}: {{last_err}}",
        file=sys.stderr,
        flush=True,
    )
    raise SystemExit(75)


cfg_dict = {{
    kk: vv
    for kk, vv in raw.items()
    if not kk.startswith("_slurm_child")
}}

cfg = Config(**cfg_dict)

raise SystemExit(
    run_pipeline(
        cfg,
        _slurm_child_payload=raw,
    )
)
""".format(
        repo_root=str(repo_root),
        cfg_path=str(cfg_path),
    ).strip()

    shell_cmd = (
        "set -euo pipefail; "
        f"{shlex.quote(str(pyexe))} -c {shlex.quote(py_code)}"
    )
    return "bash -c " + shlex.quote(shell_cmd)


# -----------------------------
# FIMO helpers
# -----------------------------
def _concat_tsvs(out_tsv: Path, in_tsvs: list[Path]) -> None:
    """Concatenate TSVs through a temporary file, then atomically promote."""
    out_tsv = Path(out_tsv)
    out_tsv.parent.mkdir(parents=True, exist_ok=True)
    if not in_tsvs:
        return

    tmp_tsv = out_tsv.with_name(out_tsv.name + ".tmp")
    tmp_tsv.unlink(missing_ok=True)
    with open(tmp_tsv, "w") as w:
        wrote_any = False
        for i, p in enumerate(in_tsvs):
            if not p.exists():
                continue
            with open(p, "r") as r:
                if not wrote_any:
                    for line in r:
                        w.write(line)
                    wrote_any = True
                else:
                    header_skipped = False
                    for line in r:
                        if line.startswith("#"):
                            continue
                        if not header_skipped:
                            header_skipped = True
                            continue
                        w.write(line)
    if not wrote_any:
        tmp_tsv.unlink(missing_ok=True)
        return
    _atomic_replace(tmp_tsv, out_tsv)


def _summarize_fimo_sig_hits_score(
    *,
    raw_fimo_db_tsv: Path,
    out_sig_tsv: Path,
    db_alias: str,
    q_cutoff: float,
    expected_motifs: Optional[list[tuple[str, str]]] = None,
    seq_ids: Optional[list[str]] = None,
) -> None:
    """
    Summarize significant FIMO hits into a wide table.

    If expected_motifs and seq_ids are provided, the output schema is fixed by the
    motif DB and the output row set is fixed by the supplied sequence IDs. Missing
    motif columns and missing sequence rows are zero-filled. This is the key behavior
    needed for identical columns across arbitrary FASTA inputs.
    """
    out_sig_tsv.parent.mkdir(parents=True, exist_ok=True)

    if seq_ids is not None:
        wide = pd.DataFrame({"seq_id": list(seq_ids)})
    else:
        wide = pd.DataFrame({"seq_id": []})

    if not raw_fimo_db_tsv.exists() or raw_fimo_db_tsv.stat().st_size == 0:
        if expected_motifs is not None:
            expected_cols = []
            for motif_id, motif_alt_id in expected_motifs:
                token = (
                    f"{db_alias}_"
                    f"motif_id_{_safe_col_token(motif_id)}_"
                    f"alt_id_{_safe_col_token(motif_alt_id)}"
                )
                expected_cols.append(f"fimo_n_{token}")
                expected_cols.append(f"fimo_score_{token}")
            wide = _add_missing_schema_columns(wide, sorted(set(expected_cols)), fill_value=0.0)
        _atomic_to_csv(wide, out_sig_tsv, sep="\t", index=False)
        return

    df = pd.read_csv(raw_fimo_db_tsv, sep="\t", engine="python", comment="#")
    needed = {"motif_id", "motif_alt_id", "sequence_name", "score", "q-value"}
    missing = needed - set(df.columns)
    if missing:
        raise RuntimeError(f"Missing columns in {raw_fimo_db_tsv}: {sorted(missing)}")

    df = df.copy()

    # FIMO/MEME outputs do not always carry motif_alt_id through normalized
    # chunk-level raw tables.  If motif_alt_id is missing/blank/NaN, recover it
    # from the fixed motif schema parsed from the MEME database.  This is
    # critical because pandas groupby drops NaN keys by default; without this
    # fill step, significant raw hits can be silently excluded and the final
    # fixed-schema fimo_sig table becomes all zero.
    if "motif_id" in df.columns:
        df["motif_id"] = df["motif_id"].astype(str)
    if "motif_alt_id" not in df.columns:
        df["motif_alt_id"] = pd.NA
    if expected_motifs is not None:
        motif_alt_map = {str(motif_id): str(motif_alt_id) for motif_id, motif_alt_id in expected_motifs}
        alt_mapped = df["motif_id"].astype(str).map(motif_alt_map)
    else:
        alt_mapped = df["motif_id"].astype(str)
    # Ensure this column can receive string motif names even when pandas
    # inferred float dtype from an all-NaN motif_alt_id column.
    df["motif_alt_id"] = df["motif_alt_id"].astype("object")
    motif_alt = df["motif_alt_id"]
    missing_alt = (
        motif_alt.isna()
        | motif_alt.astype(str).str.strip().eq("")
        | motif_alt.astype(str).str.lower().isin({"nan", "none", "na", "<na>"})
    )
    df.loc[missing_alt, "motif_alt_id"] = alt_mapped.loc[missing_alt]
    df["motif_alt_id"] = df["motif_alt_id"].fillna(df["motif_id"]).astype(str)

    df["q-value"] = pd.to_numeric(df["q-value"], errors="coerce")
    df["score"] = pd.to_numeric(df["score"], errors="coerce")

    sig = df[(df["q-value"].notna()) & (df["q-value"] <= q_cutoff) & (df["score"].notna())].copy()

    if not sig.empty:
        g = (
            sig.groupby(["sequence_name", "motif_id", "motif_alt_id"], sort=False)
            .agg(n_hits=("score", "size"), mean_score=("score", "mean"))
            .reset_index()
        )

        g["motif_token"] = (
            "motif_id_"
            + g["motif_id"].map(_safe_col_token)
            + "_alt_id_"
            + g["motif_alt_id"].map(_safe_col_token)
        )

        n_w = g.pivot(index="sequence_name", columns="motif_token", values="n_hits").fillna(0).astype(int)
        s_w = g.pivot(index="sequence_name", columns="motif_token", values="mean_score").fillna(0.0).astype(float)

        n_w.columns = [f"fimo_n_{db_alias}_{c}" for c in n_w.columns]
        s_w.columns = [f"fimo_score_{db_alias}_{c}" for c in s_w.columns]

        observed = pd.concat([n_w, s_w], axis=1).reset_index().rename(columns={"sequence_name": "seq_id"})

        if seq_ids is not None:
            wide = pd.DataFrame({"seq_id": list(seq_ids)}).merge(observed, on="seq_id", how="left")
        else:
            wide = observed

    if expected_motifs is not None:
        expected_cols = []
        for motif_id, motif_alt_id in expected_motifs:
            token = (
                f"{db_alias}_"
                f"motif_id_{_safe_col_token(motif_id)}_"
                f"alt_id_{_safe_col_token(motif_alt_id)}"
            )
            expected_cols.append(f"fimo_n_{token}")
            expected_cols.append(f"fimo_score_{token}")
        wide = _add_missing_schema_columns(wide, sorted(set(expected_cols)), fill_value=0.0)

    value_cols = [c for c in wide.columns if c != "seq_id"]
    if value_cols:
        wide[value_cols] = wide[value_cols].fillna(0.0)

    cols = ["seq_id"] + sorted([c for c in wide.columns if c.startswith(f"fimo_n_{db_alias}_")]) + sorted(
        [c for c in wide.columns if c.startswith(f"fimo_score_{db_alias}_")]
    )
    wide = wide.loc[:, cols]
    _atomic_to_csv(wide, out_sig_tsv, sep="\t", index=False)



# -----------------------------
# feature execution
# -----------------------------
def _run_features_on_fasta(
    *,
    config: Config,
    fasta1: Optional[Path],
    fasta2: Optional[Path],
    dnashape_eligible: bool,
    dependency_errors: Dict[str, str],
    motif_db_paths: Optional[list[Path]],
    deepbind_assets: Optional[dict] = None,
    progress: Optional[ProgressLogger] = None,
    progress_index_offset: int = 0,
    feature_names: Optional[List[str]] = None,
) -> Tuple[pd.DataFrame, Dict[str, Any]]:
    feats = resolve_features(feature_names if feature_names is not None else config.features)
    outdir = Path(config.outdir)

    base_seq_ids = _read_seq_ids_from_fasta(fasta1)
    base = pd.DataFrame({"seq_id": base_seq_ids})

    extra = {"dnashape_eligible": dnashape_eligible}

    dep_failed = set(dependency_errors.keys())
    feature_meta: Dict[str, Any] = {"features": []}
    per_feature_tables: List[pd.DataFrame] = []

    is_paired = bool(fasta1 and fasta2)

    def _run_one_side(feat, feat_name: str, fasta_path: Optional[Path], side: Optional[str]) -> Optional[pd.DataFrame]:
        if fasta_path is None:
            return None

        ctx = FeatureContext(
            config=config,
            fasta1=str(fasta_path),
            fasta2=None,
            extra={
                **extra,
                **({"motif_db_paths": [str(p) for p in motif_db_paths]}
                   if feat_name == "fimo" and motif_db_paths else {}),
                   **({"deepbind_assets": deepbind_assets}
                      if feat_name == "deepbind" and deepbind_assets is not None else {}),
                "chunk_id": config.prefix,
                "input_tag": side or "input1",
            },
        )

        feat.check_deps(ctx)
        df = feat.compute(ctx)

        if feat_name == "dnashape" and ctx.extra is not None:
            stats = ctx.extra.get("dnashape_preprocess_stats")
            if stats and stats.get("enabled") and progress is not None:
                progress.note(
                    "DNASHAPE_PREPROCESS "
                    f"prefix={config.prefix} "
                    f"input_tag={side or 'input1'} "
                    f"window_size={stats.get('window_size')} "
                    f"center_policy={stats.get('center_policy')} "
                    f"truncated_sequences={stats.get('n_truncated')} "
                    f"unchanged_sequences={stats.get('n_unchanged')} "
                    f"input_len={stats.get('input_min_len')}-{stats.get('input_max_len')} "
                    f"output_len={stats.get('output_min_len')}-{stats.get('output_max_len')} "
                    f"stats={stats.get('stats_path')}"
                )

        if df is None or len(df) == 0:
            return df

        if "seq_id" not in df.columns:
            raise RuntimeError(f"Feature '{feat_name}' compute() must return column 'seq_id'.")
        if df["seq_id"].duplicated().any():
            raise RuntimeError(f"Feature '{feat_name}' returned duplicate seq_id rows.")

        return _namespace_feature_columns(df, feat_name, side=side)

    for feat_pos, feat in enumerate(feats, start=1):
        feat_name = getattr(feat, "name", feat.__class__.__name__)
        progress_idx = progress_index_offset + feat_pos
        fm: Dict[str, Any] = {"name": feat_name, "status": "planned"}
        start_ts = None

        try:
            if feat_name in dep_failed:
                fm["status"] = "skipped"
                fm["reason"] = f"dependency_check_failed: {dependency_errors[feat_name]}"
                feature_meta["features"].append(fm)
                if progress is not None:
                    progress.feature_skip(f"{config.prefix}:{feat_name}", progress_idx, fm["reason"])
                continue

            if progress is not None:
                start_ts = progress.feature_start(f"{config.prefix}:{feat_name}", progress_idx)

            feat_dir = outdir / ".out" / "features"
            feat_dir.mkdir(parents=True, exist_ok=True)

            if is_paired:
                df1 = _run_one_side(feat, feat_name, fasta1, "input1")
                df2 = _run_one_side(feat, feat_name, fasta2, "input2")

                if (df1 is None or len(df1) == 0) and (df2 is None or len(df2) == 0):
                    fm["status"] = "ran"
                    fm["note"] = "feature returned empty table on both inputs"
                    feature_meta["features"].append(fm)
                    if progress is not None:
                        progress.feature_done(f"{config.prefix}:{feat_name}", progress_idx, start_ts, detail="no rows returned")
                    continue

                merged_pair = base.copy()
                if df1 is not None and len(df1) > 0:
                    merged_pair = merged_pair.merge(df1, on="seq_id", how="left")
                if df2 is not None and len(df2) > 0:
                    merged_pair = merged_pair.merge(df2, on="seq_id", how="left")

                table_path = feat_dir / f"{config.prefix}.{feat_name}.tsv"
                _atomic_to_csv(merged_pair, table_path, sep="\t", index=False)

                fm["status"] = "ran"
                fm["table"] = str(table_path)
                fm["mode"] = "paired"
                feature_meta["features"].append(fm)
                per_feature_tables.append(merged_pair)
                if progress is not None:
                    progress.feature_done(f"{config.prefix}:{feat_name}", progress_idx, start_ts, detail=f"table={table_path.name}")

            else:
                df = _run_one_side(feat, feat_name, fasta1, None)

                if df is None or len(df) == 0:
                    fm["status"] = "ran"
                    fm["note"] = "feature returned empty table"
                    feature_meta["features"].append(fm)
                    if progress is not None:
                        progress.feature_done(f"{config.prefix}:{feat_name}", progress_idx, start_ts, detail="no rows returned")
                    continue

                table_path = feat_dir / f"{config.prefix}.{feat_name}.tsv"
                _atomic_to_csv(df, table_path, sep="\t", index=False)

                fm["status"] = "ran"
                fm["table"] = str(table_path)
                feature_meta["features"].append(fm)
                per_feature_tables.append(df)
                if progress is not None:
                    progress.feature_done(f"{config.prefix}:{feat_name}", progress_idx, start_ts, detail=f"table={table_path.name}")

        except Exception as e:
            fm["status"] = "failed"
            fm["error"] = str(e)
            feature_meta["features"].append(fm)
            if progress is not None:
                progress.feature_fail(f"{config.prefix}:{feat_name}", progress_idx, start_ts, str(e))
            if config.strict:
                raise
            log.warning("Feature '%s' failed: %s", feat_name, e)

    merged = base
    for df in per_feature_tables:
        cols = [c for c in df.columns if c != "seq_id"]
        if not cols:
            continue
        merged = merged.merge(df, on="seq_id", how="left")

    merged["_seq_i"] = merged["seq_id"].map(_parse_seq_index)
    merged = merged.sort_values("_seq_i").drop(columns=["_seq_i"]).reset_index(drop=True)

    return merged, feature_meta


# -----------------------------
# categories
# -----------------------------
def _build_features_and_categories(outdir: Path, prefix: str) -> None:
    outdir = Path(outdir)

    features_path = outdir / f"{prefix}.features.tsv"
    if not features_path.exists():
        log.warning("No %s found; cannot build categories.", features_path)
        return

    FEATURE_CATEGORY = {
        "core": "core",
        "polyrun": "sequence_composition",
        "gc": "sequence_composition",
        "fimo": "motif_hits_summary",
        "fimo_sig": "motif_hits_sig",
        "fimo_sig_hit": "motif_hits_sig",
        "kmer": "sequence_composition",
        "dnashape": "dna_shape",
        "deepbind": "motif_models",
        "deepsea": "regulatory_activity",
    }
    FEATURE_DESC = {
        "core": "Core identifier columns.",
        "polyrun": "Maximum homopolymer run lengths (polyA/polyT/polyC/polyG).",
        "gc": "GC content and related sequence composition metrics.",
        "fimo": "Motif scanning summary metrics (FIMO) per DB.",
        "fimo_sig": "Significant motif hit counts + mean scores per motif (q-value filtered).",
        "fimo_sig_hit": "Wide per-motif significant hit counts + mean scores (q-filtered).",
        "kmer": "k-mer counts (default 5-mers) across A/C/G/T windows.",
        "dnashape": "DNA shape features computed by DNAshapeR (per-position HelT/Roll/MGW/etc.; NA filled with 0).",
        "deepbind": "DeepBind per-sequence binding model scores (one column per model ID).",
        "deepsea": "HumanBase DeepSEA/Sei regulatory activity predictions per sequence.",
    }

    rows = [
        {
            "column": "seq_id",
            "feature": "core",
            "category": FEATURE_CATEGORY["core"],
            "level": "sequence",
            "description": "Sequence identifier (after sanitization).",
            "source_file": f"{prefix}.features.tsv",
        }
    ]

    feat_cols = pd.read_csv(features_path, sep="\t", nrows=0, engine="python").columns.tolist()
    for c in feat_cols:
        if c == "seq_id":
            continue

        feat = "unknown"
        if c.startswith("polyrun."):
            feat = "polyrun"
        elif c.startswith("gc."):
            feat = "gc"
        elif c.startswith("kmer."):
            feat = "kmer"
        elif c.startswith("dnashape."):
            feat = "dnashape"
        elif c.startswith("fimo_sig."):
            feat = "fimo_sig_hit"
        elif c.startswith("fimo_n_") or c.startswith("fimo_score_"):
            feat = "fimo_sig_hit"
        elif c.startswith("fimo_") or c.startswith("fimo."):
            feat = "fimo"
        elif c.startswith("deepbind."):
            feat = "deepbind"
        elif c.startswith("deepsea."):
            feat = "deepsea"

        rows.append(
            {
                "column": c,
                "feature": feat,
                "category": FEATURE_CATEGORY.get(feat, "unknown"),
                "level": "sequence",
                "description": FEATURE_DESC.get(feat, ""),
                "source_file": f"{prefix}.features.tsv",
            }
        )

    cats = pd.DataFrame(rows).drop_duplicates(subset=["level", "column"], keep="first")
    out_cats = outdir / f"{prefix}.features_categories.tsv"
    _atomic_to_csv(cats, out_cats, sep="\t", index=False)
    log.info("Wrote feature categories: %s", out_cats)


# -----------------------------
# final merge validation helpers
# -----------------------------
def _validate_final_table_or_raise(path: Path, *, expected_seq_ids: list[str], expected_cols: Optional[int] = None) -> Dict[str, Any]:
    ok, reason, info = _validate_tsv_table(
        path,
        expected_rows=len(expected_seq_ids),
        expected_cols=expected_cols,
        expected_seq_ids=expected_seq_ids,
        require_seq_id=True,
    )
    if not ok:
        raise RuntimeError(f"Final output validation failed for {path}: {reason}")
    return info


def _write_merge_report(path: Path, rows: list[Dict[str, Any]]) -> None:
    report_cols = [
        "feature",
        "status",
        "expected_rows",
        "observed_rows",
        "observed_columns",
        "missing_vs_backbone",
        "extra_vs_backbone",
        "duplicated_seq_ids",
        "join_type",
        "path",
        "message",
    ]
    df = pd.DataFrame(rows)
    for c in report_cols:
        if c not in df.columns:
            df[c] = ""
    _atomic_to_csv(df.loc[:, report_cols], path, sep="\t", index=False)


def _raise_on_bad_merge_report(rows: list[Dict[str, Any]]) -> None:
    """Abort final writing when feature-level merges report row-set problems."""
    bad: list[str] = []
    for r in rows:
        status = str(r.get("status", "")).upper()
        missing = r.get("missing_vs_backbone", 0)
        extra = r.get("extra_vs_backbone", 0)
        duplicated = r.get("duplicated_seq_ids", 0)
        try:
            missing_i = int(missing)
        except Exception:
            missing_i = 0 if str(missing).strip() in {"", "0", "NA"} else 1
        try:
            extra_i = int(extra)
        except Exception:
            extra_i = 0 if str(extra).strip() in {"", "0", "NA"} else 1
        try:
            dup_i = int(duplicated)
        except Exception:
            dup_i = 0 if str(duplicated).strip() in {"", "0", "NA"} else 1
        if status in {"ERROR", "FAIL"} or missing_i or extra_i or dup_i:
            bad.append(
                f"feature={r.get('feature')} status={status} "
                f"missing={missing} extra={extra} duplicated={duplicated} message={r.get('message', '')}"
            )
    if bad:
        raise RuntimeError(
            "Final merge validation failed; refusing to write final feature table. "
            + "; ".join(bad[:20])
            + (" ..." if len(bad) > 20 else "")
        )


def _chunk_status_file(outdir: Path, prefix: str) -> Path:
    return Path(outdir) / "logs" / f"{prefix}.chunk_status.tsv"


def _append_chunk_status(path: Path, row: Dict[str, Any]) -> None:
    """Append one machine-readable chunk/merge status row. Best-effort and non-fatal.

    Use csv.DictWriter instead of pandas so empty fields are always preserved as
    explicit tab-separated columns. This avoids visually shifted rows when several
    optional accounting fields such as elapsed/maxrss are blank.
    """
    import csv

    cols = [
        "timestamp",
        "prefix",
        "feature",
        "chunk",
        "job_id",
        "state",
        "exit_code",
        "attempt",
        "event",
        "output_exists",
        "n_rows",
        "n_cols",
        "expected_rows",
        "expected_cols",
        "elapsed",
        "maxrss",
        "totalcpu",
        "alloccpus",
        "reqmem",
        "nodelist",
        "failure_class",
        "retryable",
        "retry_decision",
        "retry_next_attempt",
        "stdout_path",
        "stderr_path",
        "sbatch_args_effective",
        "recommended_action",
        "message",
    ]
    try:
        path = Path(path)
        path.parent.mkdir(parents=True, exist_ok=True)
        out = {c: row.get(c, "") for c in cols}
        out["timestamp"] = out.get("timestamp") or time.strftime("%Y-%m-%d %H:%M:%S")
        # Avoid embedded tabs/newlines corrupting the TSV structure.
        for k, v in list(out.items()):
            if v is None:
                out[k] = ""
            else:
                out[k] = str(v).replace("\t", " ").replace("\r", " ").replace("\n", " ")
        header = not path.exists() or path.stat().st_size == 0
        with path.open("a", newline="") as fh:
            writer = csv.DictWriter(
                fh,
                fieldnames=cols,
                delimiter="\t",
                lineterminator="\n",
                extrasaction="ignore",
            )
            if header:
                writer.writeheader()
            writer.writerow(out)
    except Exception as exc:
        log.warning("Could not append chunk status row to %s: %s", path, exc)


def _feature_aware_slurm_recommendation(feature: str, state: str, exit_code: Optional[str] = None) -> str:
    feature = str(feature or "").lower()
    state = str(state or "").upper()
    exit_code = str(exit_code or "")
    oom_like = state in {"OUT_OF_MEMORY", "OOM", "OUT_OF_ME+"} or exit_code.startswith("0:125")
    timeout_like = state in {"TIMEOUT", "TIMEOUT+"}
    if state in {"PREEMPTED", "NODE_FAIL"}:
        return "Retry automatically if retry budget remains; otherwise rerun the same chunk."
    if oom_like:
        if feature in {"fimo", "fimo_sig"}:
            return "OOM: increase child_mem or reduce FIMO chunk_size; if merge failed, use a larger separate merge job."
        if feature in {"deepsea", "sei", "sei_local"}:
            return "OOM: reduce deepsea/sei chunk_size or increase child_mem; keep final merge as high-memory job."
        if feature == "dnashape":
            return "OOM: reduce dnashape chunk_size or increase child_mem; consider --dnashape-window-size for positional output width."
        if feature == "kmer":
            return "OOM: reduce kmer chunk_size or increase child_mem; output width can drive memory."
        if feature == "deepbind":
            return "OOM is unexpected for DeepBind; check stderr, then increase child_mem modestly or reduce chunk_size."
        return "OOM: increase child_mem or reduce feature chunk_size."
    if timeout_like:
        if feature == "deepbind":
            return "TIMEOUT: reduce deepbind chunk_size first; benchmark suggests ~3.7 sec per sequence; alternatively increase child_time."
        if feature in {"deepsea", "sei", "sei_local"}:
            return "TIMEOUT: increase child_time or reduce deepsea/sei chunk_size."
        if feature in {"fimo", "fimo_sig"}:
            return "TIMEOUT: increase child_time or reduce FIMO chunk_size."
        if feature == "dnashape":
            return "TIMEOUT: increase child_time or reduce dnashape chunk_size."
        return "TIMEOUT: increase child_time or reduce chunk_size."
    if state == "FAILED":
        return "FAILED: inspect child stdout/stderr; do not retry blindly unless the error is transient."
    if state == "CANCELLED":
        return "CANCELLED: check whether this was user/system cancellation; rerun if appropriate."
    return "Inspect stdout/stderr and rerun after fixing the underlying issue."



def _stderr_looks_like_transient_shared_fs(stderr_path: Optional[Path]) -> bool:
    return diagnose_failure("FAILED", None, stderr_path).classification == "transient_shared_filesystem"


def _classify_slurm_failure(
    feature: str,
    state: str,
    exit_code: Optional[str] = None,
    stderr_path: Optional[Path] = None,
) -> str:
    """Compatibility wrapper for the action-oriented failure classifier."""
    return diagnose_failure(state, exit_code, stderr_path).classification


def _is_recoverable_slurm_state(state: str) -> bool:
    """States safe to retry without changing resources by default."""
    state_u = str(state or "").upper().split()[0].split("+")[0]
    return state_u in {"PREEMPTED", "NODE_FAIL", "REVOKED", "BOOT_FAIL"}


def _test_override_slurm_terminal_state(
    *,
    config: Config,
    cdir: Path,
    feat_name: str,
    cid: int,
    job_id: str,
    state: Optional[str],
    exit_code: Optional[str],
) -> tuple[Optional[str], Optional[str], bool]:
    """Optional test hook to simulate one transient Slurm failure.

    Set, for example:
      SEQFEAT_TEST_FAIL_ONCE=deepbind:0000:PREEMPTED

    The first matching completed child job is treated as the requested state and
    then retried. A marker file in the chunk directory prevents repeated forced
    failure on the retry. This is intentionally environment-variable gated and
    has no effect in normal production runs.
    """
    spec = os.environ.get("SEQFEAT_TEST_FAIL_ONCE", "").strip()
    if not spec:
        return state, exit_code, state in SLURM_TERMINAL_STATES if state else False
    parts = [x.strip() for x in spec.split(":")]
    if len(parts) != 3:
        return state, exit_code, state in SLURM_TERMINAL_STATES if state else False
    want_feat, want_chunk, forced_state = parts
    forced_state = forced_state.upper()
    chunk_str = f"{int(cid):04d}"
    if want_feat != str(feat_name) or want_chunk != chunk_str:
        return state, exit_code, state in SLURM_TERMINAL_STATES if state else False
    marker = Path(cdir) / f".SEQFEAT_TEST_FAIL_ONCE.{want_feat}.chunk_{chunk_str}.{forced_state}"
    if marker.exists():
        return state, exit_code, state in SLURM_TERMINAL_STATES if state else False
    marker.write_text(f"Forced one-time test failure for job_id={job_id} state={forced_state}\n")
    return forced_state, exit_code or "0:0", forced_state in SLURM_TERMINAL_STATES

def _retry_state_set(config: Config) -> set[str]:
    raw = str(getattr(config, "slurm_retry_on", "PREEMPTED,NODE_FAIL") or "")
    return {x.strip().upper() for x in raw.split(",") if x.strip()}


def _read_expected_seq_ids_for_audit(input1: Optional[Path]) -> list[str]:
    if not input1:
        return []
    try:
        if Path(input1).exists() and str(input1).lower().endswith((".fa", ".fasta", ".fna")):
            return _read_seq_ids_from_fasta(Path(input1))
    except Exception:
        return []
    return []


def audit_seqfeat(*, outdir: Path, prefix: str, input1: Optional[Path] = None, features: Optional[list[str]] = None, output: Optional[Path] = None) -> Path:
    """Write a lightweight audit TSV for a SeqFeat output directory."""
    outdir = Path(outdir)
    expected_seq_ids = _read_expected_seq_ids_for_audit(input1)
    expected_rows = len(expected_seq_ids) if expected_seq_ids else None
    if output is None:
        output = outdir / "logs" / f"{prefix}.audit.tsv"
    output = Path(output)
    output.parent.mkdir(parents=True, exist_ok=True)

    feature_names = list(features or [])
    if not feature_names:
        chunk_root = outdir / ".out" / "chunks" / prefix
        if chunk_root.exists():
            feature_names = sorted([p.name for p in chunk_root.iterdir() if p.is_dir()])
    if not feature_names:
        feature_names = ["final"]

    rows: list[Dict[str, Any]] = []
    final_path = outdir / f"{prefix}.features.tsv"
    if final_path.exists():
        ok, reason, info = _validate_tsv_table(
            final_path,
            expected_rows=expected_rows,
            expected_seq_ids=expected_seq_ids or None,
            require_seq_id=True,
        )
        rows.append({
            "scope": "final", "feature": "ALL", "status": "OK" if ok else "FAIL",
            "expected_rows": expected_rows if expected_rows is not None else "",
            "observed_rows": info.get("n_rows", ""), "observed_columns": info.get("n_cols", ""),
            "expected_chunks": "", "observed_chunks": "", "missing_chunks": "",
            "bad_row_chunks": "", "bad_column_chunks": "", "failed_jobs": "",
            "timeout_jobs": "", "oom_jobs": "", "preempted_jobs": "",
            "recommended_action": "" if ok else f"validate final table: {reason}",
            "path": str(final_path), "message": reason,
        })
    else:
        rows.append({
            "scope": "final", "feature": "ALL", "status": "MISSING",
            "expected_rows": expected_rows if expected_rows is not None else "",
            "observed_rows": "", "observed_columns": "",
            "expected_chunks": "", "observed_chunks": "", "missing_chunks": "",
            "bad_row_chunks": "", "bad_column_chunks": "", "failed_jobs": "",
            "timeout_jobs": "", "oom_jobs": "", "preempted_jobs": "",
            "recommended_action": "run merge/finalize", "path": str(final_path), "message": "final table missing",
        })

    chunk_root = outdir / ".out" / "chunks" / prefix
    for feat in feature_names:
        feat_dir = chunk_root / feat
        chunk_dirs = sorted(feat_dir.glob("chunk_*")) if feat_dir.exists() else []
        observed = 0; missing = []; bad_rows = []; bad_cols = []
        failed_jobs = []; timeout_jobs = []; oom_jobs = []; preempted_jobs = []
        ncols_seen = None
        for cdir in chunk_dirs:
            m = re.search(r"chunk_(\d+)$", cdir.name)
            cid = int(m.group(1)) if m else -1
            table = cdir / f"{prefix}.{feat}.chunk_{cid:04d}.features.tsv"
            if not table.exists():
                missing.append(cdir.name); continue
            try:
                n_rows, n_cols, header = _count_tsv_rows_and_cols(table)
                observed += 1
                if ncols_seen is None:
                    ncols_seen = n_cols
                elif n_cols != ncols_seen:
                    bad_cols.append(cdir.name)
                # row count is audited against STATUS.json if present.
                status_json = cdir / f"{prefix}.{feat}.chunk_{cid:04d}.STATUS.json"
                if status_json.exists():
                    st = json.loads(status_json.read_text())
                    exp_r = st.get("expected_rows")
                    if exp_r is not None and int(n_rows) != int(exp_r):
                        bad_rows.append(cdir.name)
            except Exception:
                bad_rows.append(cdir.name)
            # crude log/state hints
            err_files = list(cdir.glob("*.slurm.err"))
            for err in err_files:
                txt = _tail_text_file(err, 80).upper()
                if "OUT_OF_MEMORY" in txt or "OOM" in txt:
                    oom_jobs.append(cdir.name)
                if "TIMEOUT" in txt or "TIME LIMIT" in txt:
                    timeout_jobs.append(cdir.name)
                if "PREEMPT" in txt:
                    preempted_jobs.append(cdir.name)
                if "TRACEBACK" in txt or "ERROR" in txt:
                    failed_jobs.append(cdir.name)
        status = "OK"
        rec = ""
        if missing or bad_rows or bad_cols or failed_jobs or timeout_jobs or oom_jobs or preempted_jobs:
            status = "WARN"
            rec = "inspect listed chunks; rerun with --resume after fixing failed chunks"
        rows.append({
            "scope": "chunks", "feature": feat, "status": status,
            "expected_rows": expected_rows if expected_rows is not None else "",
            "observed_rows": "", "observed_columns": ncols_seen or "",
            "expected_chunks": len(chunk_dirs), "observed_chunks": observed,
            "missing_chunks": ",".join(missing[:20]), "bad_row_chunks": ",".join(bad_rows[:20]),
            "bad_column_chunks": ",".join(bad_cols[:20]), "failed_jobs": ",".join(sorted(set(failed_jobs))[:20]),
            "timeout_jobs": ",".join(sorted(set(timeout_jobs))[:20]), "oom_jobs": ",".join(sorted(set(oom_jobs))[:20]),
            "preempted_jobs": ",".join(sorted(set(preempted_jobs))[:20]),
            "recommended_action": rec, "path": str(feat_dir), "message": "",
        })

    cols = ["scope", "feature", "status", "expected_rows", "observed_rows", "observed_columns",
            "expected_chunks", "observed_chunks", "missing_chunks", "bad_row_chunks", "bad_column_chunks",
            "failed_jobs", "timeout_jobs", "oom_jobs", "preempted_jobs", "recommended_action", "path", "message"]
    df = pd.DataFrame(rows)
    for c in cols:
        if c not in df.columns:
            df[c] = ""
    _atomic_to_csv(df.loc[:, cols], output, sep="\t", index=False)
    log.info("Wrote SeqFeat audit report: %s", output)
    return output


def _merge_feature_tables_on_backbone(
    *,
    backbone_seq_ids: list[str],
    feature_tables: list[tuple[str, pd.DataFrame, Path]],
) -> tuple[pd.DataFrame, list[Dict[str, Any]]]:
    """Left-join feature tables onto the original input seq_id backbone and report row integrity."""
    backbone_seq_ids = [str(x) for x in backbone_seq_ids]
    merged = pd.DataFrame({"seq_id": backbone_seq_ids})
    backbone_set = set(backbone_seq_ids)
    report: list[Dict[str, Any]] = []

    for feat_name, df, path in feature_tables:
        if "seq_id" not in df.columns:
            report.append({
                "feature": feat_name,
                "status": "ERROR",
                "expected_rows": len(backbone_seq_ids),
                "observed_rows": int(df.shape[0]),
                "observed_columns": int(df.shape[1]),
                "missing_vs_backbone": len(backbone_seq_ids),
                "extra_vs_backbone": "NA",
                "duplicated_seq_ids": "NA",
                "join_type": "left_on_backbone",
                "path": str(path),
                "message": "missing seq_id column",
            })
            continue

        df = df.copy()
        df["seq_id"] = df["seq_id"].astype(str)
        dup_n = int(df["seq_id"].duplicated().sum())
        if dup_n:
            df = df.drop_duplicates(subset=["seq_id"], keep="first")

        obs_set = set(df["seq_id"].astype(str))
        missing = len(backbone_set - obs_set)
        extra = len(obs_set - backbone_set)
        status = "OK" if missing == 0 and extra == 0 and dup_n == 0 else "WARN"
        message_parts = []
        if missing:
            message_parts.append(f"missing_rows={missing}")
        if extra:
            message_parts.append(f"extra_rows={extra}")
        if dup_n:
            message_parts.append(f"duplicated_seq_ids={dup_n}; kept first")

        feature_cols = [c for c in df.columns if c != "seq_id"]
        if feature_cols:
            merged = merged.merge(df.loc[:, ["seq_id"] + feature_cols], on="seq_id", how="left")

        report.append({
            "feature": feat_name,
            "status": status,
            "expected_rows": len(backbone_seq_ids),
            "observed_rows": int(df.shape[0]),
            "observed_columns": int(df.shape[1]),
            "missing_vs_backbone": int(missing),
            "extra_vs_backbone": int(extra),
            "duplicated_seq_ids": int(dup_n),
            "join_type": "left_on_backbone",
            "path": str(path),
            "message": "; ".join(message_parts),
        })

    return merged, report


# -----------------------------
# main pipeline
# -----------------------------
def run_pipeline(config: Config, _slurm_child_payload: Optional[Dict[str, Any]] = None) -> int:
    """Own every Slurm submission for the lifetime of the parent workflow."""

    created_dummy_files = []

    # Generate synthetic inputs only in the parent workflow.
    # Child and subsequent merge jobs already receive resolved input paths.
    if config.dummy and config.input1 is None and not _slurm_child_payload:
        from .dummy import prepare_dummy_inputs

        if not config.keep_dummy and (
            config.submit_merge_job or config.no_final_merge
        ):
            raise ValueError(
                "Deferred dummy-input integration requires --keep-dummy."
            )

        config, created_dummy_files = prepare_dummy_inputs(config)

    try:
        executor = (getattr(config, "executor", "serial") or "serial").strip().lower()

        owns_jobs = not _slurm_child_payload and (
            executor == "slurm" or (config.submit_merge_job and not config.merge_only)
        )

        if not owns_jobs:
            return _run_pipeline_impl(config, _slurm_child_payload)

        with SlurmLifecycle(Path(config.outdir), config.prefix) as lifecycle:
            rc = _run_pipeline_impl(config, _slurm_child_payload)
            lifecycle.finish(rc)
            return rc

    finally:
        if not config.keep_dummy:
            for path in created_dummy_files:
                path.unlink(missing_ok=True)


def _run_pipeline_impl(config: Config, _slurm_child_payload: Optional[Dict[str, Any]] = None) -> int:
    requested_motif_dbs = _normalize_motif_db(getattr(config, "motif_db", None))
    feature_names = resolve_feature_names(config.features)
    fimo_selected = "fimo" in feature_names
    deepbind_selected = "deepbind" in feature_names
    motif_dbs = requested_motif_dbs if fimo_selected else []
    is_child = bool(_slurm_child_payload and _slurm_child_payload.get("_slurm_child"))

    random.seed(config.seed)
    np.random.seed(config.seed)
    log.info("Seed set to %d", config.seed)

    chunk_size = int(getattr(config, "chunk_size", 1000) or 1000)
    chunk_id = getattr(config, "chunk_id", None)
    executor = (getattr(config, "executor", "serial") or "serial").strip().lower()
    jobs = int(getattr(config, "jobs", 0) or 0)
    resume = bool(getattr(config, "resume", True))
    merge_only = bool(getattr(config, "merge_only", False))
    no_final_merge = bool(getattr(config, "no_final_merge", False))
    submit_merge_job = bool(getattr(config, "submit_merge_job", False))

    # Load resource profile early. Per-feature chunk sizes are applied after
    # feature resolution so one Slurm run can use independent chunk grids
    # for different features.
    _resource_profile_data(config)

    cache_fingerprint = None

    if not is_child and config.input1 is not None:
        from .resume_guard import guard_run

        effective_chunks = {
            feat: _feature_chunk_size(config, feat, chunk_size)
            for feat in feature_names
        }

        if "deepsea" in feature_names:
            effective_chunks["deepsea_internal_profile_chunk_size"] = (
                _feature_resource(config, "deepsea").get(
                    "deepsea_chunk_size"
                )
            )

        cache_fingerprint = guard_run(
            config,
            feature_names,
            effective_chunks,
            {
                "input1": detect_format(config.input1),
                "input2": (
                    detect_format(config.input2)
                    if config.input2 is not None else None
                ),
            },
        )

        log.info("Cache compatibility verified: %s", cache_fingerprint)

    outdir = Path(config.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    motif_db_paths = None
    motif_resolution = "not_required"
    if fimo_selected:
        if not motif_dbs:
            raise RuntimeError("Feature 'fimo' requires --motif-db")
        if is_child and "_slurm_child_motif_db_paths" in _slurm_child_payload:
            motif_db_paths = _read_parent_motif_paths(_slurm_child_payload, motif_dbs)
            motif_resolution = "parent_resolved"
        else:
            # Compatibility with previously generated FIMO-only child payloads.
            motif_db_paths = _resolve_motif_db_paths(config)
            motif_resolution = "legacy_child_resolved" if is_child else "resolved_here"
    elif requested_motif_dbs:
        log.info("Ignoring motif DB options because FIMO is not selected.")
    deepbind_assets = None
    deepbind_resolution = "not_required"
    asset_dependency_errors: Dict[str, str] = {}

    if deepbind_selected:
        if is_child:
            # An inherited descriptor is an integrity contract.
            # Never silently downgrade a failed child to a skip.
            deepbind_assets = _read_parent_deepbind_assets(
                _slurm_child_payload
            )
            deepbind_resolution = "parent_resolved"
        else:
            try:
                deepbind_assets = _resolve_pipeline_deepbind_assets(config)
                deepbind_resolution = "resolved_here"
            except Exception as e:
                if config.strict or merge_only:
                    raise

                asset_dependency_errors["deepbind"] = str(e)
                deepbind_resolution = "failed"
                log.warning(
                    "DeepBind asset resolution failed "
                    "(feature will be skipped): %s", e
                )

    asset_fingerprints = {}

    if not is_child:
        from .resume_guard import (
            fingerprint_fimo_assets,
            fingerprint_deepbind_assets,
        )

        if motif_db_paths is not None:
            asset_fingerprints["fimo"] = fingerprint_fimo_assets(
                config, motif_dbs, motif_db_paths
            )

        if deepbind_assets is not None:
            asset_fingerprints["deepbind"] = fingerprint_deepbind_assets(
                config, deepbind_assets
            )

    if (
        not is_child
        and "deepsea" in feature_names
        and getattr(config, "deepsea_backend", "api") == "sei_local"
    ):
        from .features.sei_local import resolve_sei_assets
        from .resume_guard import fingerprint_sei_assets

        try:
            sei_assets = resolve_sei_assets(config)

        except Exception as exc:
            if config.strict or merge_only:
                raise

            asset_dependency_errors["deepsea"] = str(exc)

            log.warning(
                "Local Sei asset resolution failed "
                "(feature will be skipped): %s",
                exc,
            )

        else:
            # An incompatible asset fingerprint is always fatal,
            # including in non-strict mode.
            asset_fingerprints["deepsea"] = fingerprint_sei_assets(
                config, sei_assets
            )

    expected_motifs_by_db: Dict[str, list[tuple[str, str]]] = {}
    if motif_db_paths is not None and not is_child:
        expected_motifs_by_db = {
            db: _parse_meme_motifs_for_schema(Path(db_path))
            for db, db_path in zip(motif_dbs, motif_db_paths)
        }

    if not config.dummy and not config.input1:
        log.error("input1 is required unless --dummy")
        return 2

    fmt1 = detect_format(config.input1) if config.input1 else "fasta"
    fmt2 = detect_format(config.input2) if (config.mode == "paired" and config.input2) else None

    resolved_genome_fasta = None

    if fmt1 in {"bed", "vcf_tsv"} and config.genome:
        resolved_genome_fasta = ensure_genome_fasta(
            config.genome,
            config.asset_dir,
            auto_download=(not config.no_auto_download),
        )

        if not is_child:
            from .resume_guard import fingerprint_reference_genome

            asset_fingerprints["reference_genome"] = (
                fingerprint_reference_genome(
                    config, resolved_genome_fasta
                )
            )

    id_map_paths: Dict[str, str] = {}
    gate_extra: Dict[str, Any] = {"input_format_1": fmt1, "input_format_2": fmt2}

    rec1_s = None
    rec2_s = None
    df1_s: Optional[pd.DataFrame] = None
    fasta1_path: Optional[Path] = None
    fasta2_path: Optional[Path] = None
    genome_fa: Optional[Path] = resolved_genome_fasta
    dnashape_eligible: bool = True

    if fmt1 == "fasta":
        rec1 = read_fasta(config.input1)
        rec1_s, map1 = sanitize_fasta(rec1, config.outdir, config.prefix, config.sanitize)
        if map1 is not None:
            p = write_id_map(map1, config.outdir, config.prefix, "input1")
            id_map_paths["input1"] = str(p)

        fasta1_path = outdir / f"{config.prefix}.input1.sanitized.fa"
        _write_fasta_records(fasta1_path, rec1_s)
        gate_extra["sanitized_fasta_1"] = str(fasta1_path)
        n_records = len(rec1_s)

        dnashape_eligible = _dnashape_eligible_from_fasta(rec1_s)
        if not dnashape_eligible:
            if _dnashape_window_enabled(config):
                log.info("FASTA input1 has mixed lengths; DNAshape fixed-window preprocessing is enabled.")
            else:
                log.warning("FASTA input1 has mixed lengths; DNAshapeR may fail unless --dnashape-window-size is used.")

        if config.mode == "paired":
            rec2 = read_fasta(config.input2)
            rec2_s, map2 = sanitize_fasta(rec2, config.outdir, config.prefix, config.sanitize)

            if len(rec2_s) != len(rec1_s):
                log.error("Paired FASTA inputs must have the same number of sequences.")
                return 2

            rec2_s = [replace(r, name=rec1_s[i].name) for i, r in enumerate(rec2_s)]

            if map2 is not None:
                p = write_id_map(map2, config.outdir, config.prefix, "input2")
                id_map_paths["input2"] = str(p)

            fasta2_path = outdir / f"{config.prefix}.input2.sanitized.fa"
            _write_fasta_records(fasta2_path, rec2_s)
            gate_extra["sanitized_fasta_2"] = str(fasta2_path)

            dn2 = _dnashape_eligible_from_fasta(rec2_s)
            dnashape_eligible = dnashape_eligible and dn2
            if not dn2:
                if _dnashape_window_enabled(config):
                    log.info("FASTA input2 has mixed lengths; DNAshape fixed-window preprocessing is enabled.")
                else:
                    log.warning("FASTA input2 has mixed lengths; DNAshapeR may fail unless --dnashape-window-size is used.")

    elif fmt1 == "bed":
        if not config.genome:
            log.error("--genome is required for BED input")
            return 2
        df1 = read_bed(config.input1)
        df1_s, map1, had_name = sanitize_bed(df1, config.outdir, config.prefix, config.sanitize)
        if map1 is not None:
            p = write_id_map(map1, config.outdir, config.prefix, "input1")
            id_map_paths["input1"] = str(p)
        gate_extra["bed_name_existed"] = bool(had_name)

        dnashape_eligible = True
        n_records = int(df1_s.shape[0])

    elif fmt1 == "vcf_tsv":
        if config.mode == "paired":
            log.info("VCF TSV input detected: ignoring --mode paired; emits ref+alt from input1.")
        if config.input2 is not None:
            log.error("VCF TSV does not accept --input2.")
            return 2
        if not config.genome:
            log.error("--genome is required for VCF TSV input")
            return 2

        df1 = read_vcf_tsv(config.input1)
        df1_s, map1, had_id = sanitize_vcf_tsv(df1, config.outdir, config.prefix, config.sanitize)
        if map1 is not None:
            p = write_id_map(map1, config.outdir, config.prefix, "input1")
            id_map_paths["input1"] = str(p)
        gate_extra["vcf_name_existed"] = bool(had_id)

        n_records = int(df1_s.shape[0])
        dnashape_eligible = True

    else:
        log.error("Unsupported input1 format: %s", fmt1)
        return 2

    if config.mode == "paired":
        if not config.input2:
            log.error("--input2 is required when --mode paired")
            return 2

        if fmt1 != fmt2:
            log.error("Paired mode requires matching input formats: got %s vs %s", fmt1, fmt2)
            return 2

        if fmt1 == "bed":
            log.error("Paired BED mode is not implemented yet.")
            return 2

        if fmt1 == "vcf_tsv":
            log.error("VCF TSV already defines ref/alt internally; do not use --mode paired with --input2.")
            return 2

    if fmt1 == "vcf_tsv":
        gate_extra["requested_mode"] = config.mode
        config = replace(config, mode="paired")
        gate_extra["effective_mode"] = "paired"
        log.info("Variant TSV: using effective paired ref/alt processing.")

    chunks_root = outdir / ".out" / "chunks" / config.prefix
    chunks_root.mkdir(parents=True, exist_ok=True)

    resolved_features: List[str] = []
    dependency_errors: Dict[str, str] = dict(
        asset_dependency_errors
    )

    try:
        feats = resolve_features(feature_names)
        for feat in feats:
            feat_name = getattr(feat, "name", feat.__class__.__name__)
            ctx_dep = FeatureContext(
                config=config,
                fasta1=str(fasta1_path) if fasta1_path else None,
                fasta2=str(fasta2_path) if fasta2_path else None,
                extra={
                    "dnashape_eligible": dnashape_eligible,
                    "input_fasta_deferred": (
                        fmt1 in {"bed", "vcf_tsv"} and not is_child
                    ),
                    **({"motif_db_paths": [str(p) for p in motif_db_paths]}
                       if feat_name == "fimo" and motif_db_paths else {}),
                       **({"deepbind_assets": deepbind_assets}
                          if feat_name == "deepbind" and deepbind_assets is not None else {}),
                },
            )
            resolved_features.append(feat_name)

            if feat_name in dependency_errors:
                continue

            # Merge-only validates existing computational results.
            # Asset resolution and fingerprint validation remain mandatory,
            # but feature computation dependencies are not required.
            if merge_only:
                log.debug(
                    "Merge-only: skipping computational dependency check for %s",
                    feat_name,
                )
                continue

            try:
                feat.check_deps(ctx_dep)
            except Exception as e:
                dependency_errors[feat_name] = str(e)
                if config.strict or is_child or merge_only:
                    raise
                log.warning("Dependency check failed for feature '%s' (will be skipped): %s", feat_name, e)

    except Exception as e:
        log.error("Feature dependency check failed: %s", e)
        return 2

    # Treat DeepSEA like the other features for chunked execution so it can be
    # dispatched as per-chunk/per-feature tasks under the selected executor
    # (including Slurm child jobs). Local Sei execution still happens inside
    # each child task itself via the deepsea feature backend.
    chunked_feature_names = [
        feat_name
        for feat_name in resolved_features
        if feat_name not in dependency_errors
    ]

    if dependency_errors:
        log.warning(
            "Features excluded from execution due to "
            "dependency failures: %s",
            ", ".join(sorted(dependency_errors)),
        )

    if not chunked_feature_names:
        log.error(
            "No executable features remain after "
            "dependency validation."
        )
        return 2

    deepsea_enabled = "deepsea" in chunked_feature_names
    one_shot_feature_names: List[str] = []
    feature_index = {feat_name: idx for idx, feat_name in enumerate(chunked_feature_names)}

    # Independent per-feature chunk grids. Each feature can use its own
    # resource-profile chunk_size in the same run. Chunk directories are
    # feature-scoped to avoid collisions when chunk counts differ.
    feature_chunks: Dict[str, List[Dict[str, Any]]] = {}
    for feat_name in chunked_feature_names:
        feat_chunk_size = _feature_chunk_size(config, feat_name, chunk_size)
        feat_ranges = _chunk_ranges(n_records, feat_chunk_size)
        feat_chunks: List[Dict[str, Any]] = []
        for cid, (s, e) in enumerate(feat_ranges):
            cdir = chunks_root / feat_name / f"chunk_{cid:04d}"
            feat_chunks.append({
                "chunk_id": cid,
                "feature": feat_name,
                "chunk_size": feat_chunk_size,
                "row_start": s,
                "row_end": e,
                "dir": str(cdir),
                "status": "planned",
            })
        feature_chunks[feat_name] = feat_chunks
        if feat_chunk_size != chunk_size:
            log.info(
                "Using resource-profile chunk_size=%s for feature=%s instead of CLI chunk_size=%s.",
                feat_chunk_size,
                feat_name,
                chunk_size,
            )

    n_chunks = max((len(v) for v in feature_chunks.values()), default=0)
    chunks = [c for feat in chunked_feature_names for c in feature_chunks.get(feat, [])]

    progress: Optional[ProgressLogger] = None
    try:
        total_feature_steps = max(1, len(chunked_feature_names) * max(1, n_chunks) + len(one_shot_feature_names))
        progress = ProgressLogger(Path(config.log_file), total=total_feature_steps)
        progress.header(
            prefix=config.prefix,
            mode=config.mode,
            n_records=n_records,
            n_chunks=n_chunks,
            executor=executor,
        )
        if dependency_errors:
            for feat_name, err in dependency_errors.items():
                progress.note(f"Dependency issue: {feat_name} | {err}")
            progress.note("")
        if _dnashape_window_enabled(config):
            progress.note(
                "DNASHAPE_PREPROCESS_CONFIG "
                f"window_size={getattr(config, 'dnashape_window_size', None)} "
                f"center_policy={getattr(config, 'dnashape_center_policy', 'middle')} "
                "applies_only_to=dnashape "
                "paired_mode=variant_assumed_at_sequence_middle "
                "single_mode=sequence_middle"
            )
            progress.note("")
    except Exception as e:
        log.warning("Could not initialize progress logger: %s", e)
        progress = None

    extra_plan = dict(gate_extra)
    extra_plan.update(
        {
            "sanitized_id_maps": id_map_paths,
            "normalized_fasta_1": str(fasta1_path) if fasta1_path else None,
            "normalized_fasta_2": str(fasta2_path) if fasta2_path else None,
            "dnashape_eligible": dnashape_eligible,
            "dnashape_preprocessing": {
                "window_size": getattr(config, "dnashape_window_size", None),
                "center_policy": getattr(config, "dnashape_center_policy", "middle"),
                "applies_only_to": "dnashape",
                "paired_mode_default": "assume variant at sequence center",
                "single_mode_default": "use sequence center",
            },
            "resolved_features": resolved_features,
            "dependency_errors": dependency_errors,
            "motif_db_resolved_paths": [str(p) for p in motif_db_paths] if motif_db_paths else None,
            "asset_initialization": {
                "motif_db_requested": requested_motif_dbs,
                "motif_db_required": fimo_selected,
                "motif_db_resolution": motif_resolution,
                "motif_schema_parsed": bool(motif_db_paths is not None and not is_child),
                "deepbind_selected": deepbind_selected,
                "deepbind_resolution": deepbind_resolution,
                "deepbind_assets": deepbind_assets,
                "deepsea_selected": "deepsea" in feature_names,
            },
            "resource_profile": _resource_profile_data(config),
            "effective_slurm_resources": _effective_slurm_resources(config, chunked_feature_names),
            "slurm_submission_backpressure": (
                BackpressureSettings.from_env().as_dict()
                if executor == "slurm" or submit_merge_job else None
            ),
            "slurm_stderr_visibility_wait_seconds": (
                stderr_wait_seconds() if executor == "slurm" else None
            ),
            "final_merge": {
                "merge_only": merge_only,
                "no_final_merge": no_final_merge,
                "submit_merge_job": submit_merge_job,
                "merge_sbatch_args": getattr(config, "merge_sbatch_args", None),
            },
            "chunking": {
                "enabled": True,
                "chunk_size": chunk_size,
                "n_records": n_records,
                "n_chunks": n_chunks,
                "executor": executor,
                "jobs": jobs,
                "resume": resume,
                "mode": "independent_per_feature_chunks",
                "per_feature": {
                    feat: {
                        "chunk_size": (feature_chunks[feat][0]["chunk_size"] if feature_chunks.get(feat) else chunk_size),
                        "n_chunks": len(feature_chunks.get(feat, [])),
                    }
                    for feat in chunked_feature_names
                },
            },
            "chunks": chunks,
            "feature_chunks": feature_chunks,
            "fimo_sig_qvalue_cutoff": float(getattr(config, "fimo_q_cutoff", FIMO_QVALUE_CUTOFF_DEFAULT)),
        }
    )
    if cache_fingerprint is not None:
        extra_plan["cache_fingerprint"] = cache_fingerprint

    extra_plan["asset_fingerprints"] = asset_fingerprints

    plan_path = _write_run_plan(config, extra=extra_plan)
    log.info("Wrote run plan: %s", plan_path)
    chunk_status_path = _chunk_status_file(outdir, config.prefix)

    if _slurm_child_payload and _slurm_child_payload.get("_slurm_child"):
        child_fasta1 = _slurm_child_payload.get("_slurm_child_fasta1")
        child_fasta2 = _slurm_child_payload.get("_slurm_child_fasta2")
        child_dn_ok = bool(_slurm_child_payload.get("_slurm_child_dnashape_eligible", True))

        # Robust child setup: ensure internal output directories exist before any
        # feature implementation tries to write auxiliary tables.
        Path(outdir, ".out", "features").mkdir(parents=True, exist_ok=True)

        feats_df, feat_meta = _run_features_on_fasta(
            config=config,
            fasta1=Path(child_fasta1) if child_fasta1 else None,
            fasta2=Path(child_fasta2) if child_fasta2 else None,
            dnashape_eligible=child_dn_ok,
            dependency_errors=dependency_errors,
            motif_db_paths=motif_db_paths,
            deepbind_assets=deepbind_assets,
            progress=progress,
            progress_index_offset=0,
            feature_names=config.features,
        )

        task_feat_path = outdir / f"{config.prefix}.features.tsv"
        task_feat_path.parent.mkdir(parents=True, exist_ok=True)
        _atomic_to_csv(feats_df, task_feat_path, sep="\t", index=False)
        _write_json(outdir / f"{config.prefix}.feature_meta.json", feat_meta)
        if not task_feat_path.exists():
            raise RuntimeError(f"Child did not successfully write feature table: {task_feat_path}")

        # A successful DeepBind child must publish the exact
        # model schema inherited from its parent.
        if deepbind_selected and "deepbind" not in dependency_errors:
            if deepbind_assets is None:
                raise RuntimeError(
                    "Missing resolved DeepBind asset descriptor "
                    "during child output validation"
                )

            child_mode = (
                "paired"
                if child_fasta1 and child_fasta2
                else "single"
            )

            schema_ok, schema_reason = _validate_deepbind_chunk_header(
                task_feat_path,
                deepbind_assets,
                child_mode,
            )

            if not schema_ok:
                raise RuntimeError(
                    f"Slurm child DeepBind output validation failed: "
                    f"table={task_feat_path} reason={schema_reason}"
                )

        log.info("Wrote Slurm child feature table: %s", task_feat_path)
        return 0

    if config.dryrun:
        if progress is not None:
            progress.summary(status="DRYRUN")
        return 0

    def chunk_done_marker(cdir: Path) -> Path:
        return cdir / "DONE"

    def feature_done_marker(cdir: Path, feat_name: str) -> Path:
        # In independent-chunk mode cdir is already feature-specific.
        return cdir / "DONE"

    def _task_prefix(feat_name: str, cid: int) -> str:
        return f"{config.prefix}.{feat_name}.chunk_{cid:04d}"

    def _task_feature_table(cdir: Path, feat_name: str, cid: int) -> Path:
        return Path(cdir) / f"{_task_prefix(feat_name, cid)}.features.tsv"

    def _feature_chunk_validation_info(cdir: Path, feat_name: str, cid: int) -> tuple[bool, str, Dict[str, Any]]:
        """Validate the expected feature-chunk table without considering DONE.

        This is used immediately after a Slurm child job completes. At that point
        the feature table may be fully valid even if the parent has not yet
        written or refreshed its DONE marker. Resume validation separately
        requires DONE plus this exact table validation.
        """
        cdir = Path(cdir)
        table_path = _task_feature_table(cdir, feat_name, cid)
        try:
            ch = _feature_chunk(feat_name, cid)
            expected_rows = int(ch["row_end"]) - int(ch["row_start"]) + 1
        except Exception:
            expected_rows = None

        status_path = cdir / f"{_task_prefix(feat_name, cid)}.STATUS.json"
        expected_cols = None
        if status_path.exists():
            try:
                status = json.loads(status_path.read_text())
                if status.get("n_cols") is not None:
                    expected_cols = int(status.get("n_cols"))
            except Exception:
                expected_cols = None

        # DeepBind schema must be derived independently from
        # the resolved asset descriptor, not from STATUS.json.
        deepbind_schema_required = (
            feat_name == "deepbind"
            and feat_name not in dependency_errors
        )

        deepbind_mode = (
            "paired"
            if (
                fmt1 == "vcf_tsv"
                or (fmt1 == "fasta" and config.mode == "paired")
            )
            else "single"
        )

        if deepbind_schema_required:
            if deepbind_assets is None:
                return False, "Missing resolved DeepBind asset descriptor", {
                    "exists": table_path.exists(),
                    "expected_rows": expected_rows,
                    "expected_cols": expected_cols,
                }

            expected_cols = len(
                _expected_deepbind_chunk_header(
                    deepbind_assets,
                    deepbind_mode,
                )
            )

        ok, reason, info = _validate_tsv_table(
            table_path,
            expected_rows=expected_rows,
            expected_cols=expected_cols,
            require_seq_id=True,
        )

        if not ok:
            return ok, reason, info

        if deepbind_schema_required:
            schema_ok, schema_reason = _validate_deepbind_chunk_header(
                table_path,
                deepbind_assets,
                deepbind_mode,
            )

            if not schema_ok:
                return False, schema_reason, info

        return ok, reason, info

    def _feature_chunk_output_valid(cdir: Path, feat_name: str, cid: int, *, require_done: bool = True) -> bool:
        """Return True only when the current output tree has a complete feature chunk.

        Resume validation is intentionally strict: DONE is accepted only when the
        expected table exists, row count equals the planned chunk size, and column
        count matches the previously recorded STATUS.json when available. This
        prevents partial or stale chunk tables from being skipped.

        For just-finished Slurm child jobs, call with require_done=False because
        the table is the authoritative artifact and the parent may write/refesh
        DONE only after validation succeeds.
        """
        cdir = Path(cdir)
        done_path = feature_done_marker(cdir, feat_name)
        table_path = _task_feature_table(cdir, feat_name, cid)
        ok, reason, info = _feature_chunk_validation_info(cdir, feat_name, cid)

        if require_done and not done_path.exists():
            if ok:
                try:
                    done_path.write_text("DONE\n")
                    log.info(
                        "Recreated missing DONE marker after validated resume output: chunk=%04d feature=%s table=%s",
                        cid,
                        feat_name,
                        table_path,
                    )
                except Exception as exc:
                    log.warning(
                        "Validated resume output exists but failed to recreate DONE marker: chunk=%04d feature=%s marker=%s error=%s",
                        cid,
                        feat_name,
                        done_path,
                        exc,
                    )
                    return False
            else:
                return False

        if not ok:
            try:
                ch = _feature_chunk(feat_name, cid)
                expected_rows = int(ch["row_end"]) - int(ch["row_start"]) + 1
            except Exception:
                expected_rows = None

            status_path = cdir / f"{_task_prefix(feat_name, cid)}.STATUS.json"
            expected_cols = None
            if status_path.exists():
                try:
                    status = json.loads(status_path.read_text())
                    if status.get("n_cols") is not None:
                        expected_cols = int(status.get("n_cols"))
                except Exception:
                    expected_cols = None

            if done_path.exists():
                log.warning(
                    "Ignoring stale DONE marker for chunk=%04d feature=%s because validation failed: %s table=%s observed_rows=%s expected_rows=%s observed_cols=%s expected_cols=%s",
                    cid,
                    feat_name,
                    reason,
                    table_path,
                    info.get("n_rows"),
                    expected_rows,
                    info.get("n_cols"),
                    expected_cols,
                )
                done_path.unlink(missing_ok=True)
            return False
        return True

    def _feature_output_dirs(cdir: Path) -> None:
        # Some feature implementations write internal tables under .out/features.
        # Make this directory unconditionally in both local and Slurm child paths.
        Path(cdir, ".out", "features").mkdir(parents=True, exist_ok=True)

    def _invalidate_feature_chunk_for_retry(cdir: Path, feat_name: str, cid: int, *, reason: str) -> None:
        """Remove completion/validation artifacts before requeueing a failed chunk.

        This is deliberately conservative: on retry, SeqFeat should not allow
        --resume to treat outputs from a failed/preempted attempt as valid.  It
        also makes the SEQFEAT_TEST_FAIL_ONCE hook exercise a true second
        SUBMIT -> DONE cycle instead of FAIL -> RETRY -> RESUME_SKIP.

        We preserve Slurm stdout/stderr logs and input FASTA files for debugging,
        but remove the authoritative feature table, STATUS.json, and DONE marker.
        Feature-specific internal directories are also removed because tools such
        as FIMO can leave nested raw outputs that should not be reused after an
        attempted retry.
        """
        cdir = Path(cdir)
        task_prefix = _task_prefix(feat_name, cid)
        paths_to_unlink = [
            feature_done_marker(cdir, feat_name),
            chunk_done_marker(cdir),
            _task_feature_table(cdir, feat_name, cid),
            cdir / f"{task_prefix}.STATUS.json",
            cdir / f"{task_prefix}.features.tsv.tmp",
        ]
        for path in paths_to_unlink:
            try:
                Path(path).unlink(missing_ok=True)
            except Exception as exc:
                raise RuntimeError(f"Could not remove retry-stale artifact {path}: {exc}") from exc

        # Remove feature-specific nested outputs that can contaminate a retry.
        # Keep top-level slurm logs/config and chunk FASTA files intact.
        dirs_to_remove = [
            cdir / str(feat_name),
            cdir / ".out" / str(feat_name),
        ]
        for d in dirs_to_remove:
            if d.exists():
                try:
                    shutil.rmtree(d)
                except Exception as exc:
                    raise RuntimeError(f"Could not remove retry-stale directory {d}: {exc}") from exc

        log.info(
            "Invalidated chunk artifacts before retry: feature=%s chunk=%04d reason=%s dir=%s",
            feat_name,
            cid,
            reason,
            cdir,
        )

    def _feature_chunk(feat_name: str, cid: int) -> Dict[str, Any]:
        try:
            return feature_chunks[feat_name][cid]
        except Exception as e:
            raise RuntimeError(f"Unknown feature chunk: feature={feat_name} chunk={cid}") from e

    def _materialize_chunk_inputs(cid: int, feat_name: str) -> tuple[Optional[Path], Optional[Path], bool]:
        ch = _feature_chunk(feat_name, cid)
        s, e = int(ch["row_start"]), int(ch["row_end"])
        cdir = Path(ch["dir"])
        cdir.mkdir(parents=True, exist_ok=True)

        chunk_prefix = f"{config.prefix}.{feat_name}.chunk_{cid:04d}"
        c_fa1: Optional[Path] = None
        c_fa2: Optional[Path] = None
        dn_ok = dnashape_eligible

        if fmt1 == "fasta":
            assert rec1_s is not None
            sub1 = rec1_s[s : e + 1]
            write_sub1 = _replace_non_acgt_with_n_records(sub1) if str(feat_name) == "deepbind" else sub1
            c_fa1 = cdir / f"{chunk_prefix}.input1.sanitized.fa"
            # Always rewrite feature-specific chunk FASTA to avoid stale files
            # from earlier failed or pre-patch runs.
            _write_fasta_records(c_fa1, write_sub1)
            dn_ok = _dnashape_eligible_from_fasta(sub1)

            if config.mode == "paired":
                assert rec2_s is not None
                sub2 = rec2_s[s : e + 1]
                write_sub2 = _replace_non_acgt_with_n_records(sub2) if str(feat_name) == "deepbind" else sub2
                c_fa2 = cdir / f"{chunk_prefix}.input2.sanitized.fa"
                _write_fasta_records(c_fa2, write_sub2)
                dn_ok = dn_ok and _dnashape_eligible_from_fasta(sub2)

        elif fmt1 == "bed":
            assert df1_s is not None and genome_fa is not None
            subdf = df1_s.iloc[s : e + 1].copy()
            c_fa1 = cdir / f"{chunk_prefix}.input1.fa"
            if not c_fa1.exists():
                c_fa1, bed_stats = bed_to_fasta(subdf, genome_fa, cdir, chunk_prefix, tag="input1")
                _write_json(cdir / "bed_stats.json", bed_stats)
            dn_ok = True

        elif fmt1 == "vcf_tsv":
            assert df1_s is not None and genome_fa is not None
            subdf = df1_s.iloc[s : e + 1].copy()
            ref_fa = cdir / f"{chunk_prefix}.ref.fa"
            alt_fa = cdir / f"{chunk_prefix}.alt.fa"
            if not ref_fa.exists() or not alt_fa.exists():
                ref_fa, alt_fa, dn_ok, vcf_stats = vcf_to_ref_alt_fastas(
                    subdf,
                    genome_fa,
                    cdir,
                    chunk_prefix,
                    flank=config.flank,
                    indel_policy=config.indel_policy,
                )
                _write_json(cdir / "vcf_stats.json", vcf_stats)
            c_fa1, c_fa2 = ref_fa, alt_fa
        else:
            raise RuntimeError(f"Unsupported format: {fmt1}")

        return c_fa1, c_fa2, dn_ok

    def run_one_chunk_feature(cid: int, feat_name: str) -> Path:
        ch = _feature_chunk(feat_name, cid)
        cdir = Path(ch["dir"])
        cdir.mkdir(parents=True, exist_ok=True)
        task_dir = cdir
        task_dir.mkdir(parents=True, exist_ok=True)
        done_path = feature_done_marker(cdir, feat_name)

        if resume and _feature_chunk_output_valid(cdir, feat_name, cid):
            log.info("Chunk %04d feature %s already done; skipping (resume).", cid, feat_name)
            ok, reason, info = _feature_chunk_validation_info(cdir, feat_name, cid)
            _append_chunk_status(chunk_status_path, {
                "prefix": config.prefix, "feature": feat_name, "chunk": f"{cid:04d}",
                "event": "RESUME_SKIP", "state": "VALIDATED", "output_exists": info.get("exists", ""),
                "n_rows": info.get("n_rows", ""), "n_cols": info.get("n_cols", ""),
                "expected_rows": info.get("expected_rows", ""), "expected_cols": info.get("expected_cols", ""),
                "message": reason,
            })
            if progress is not None:
                progress.note(f"Chunk {cid:04d} feature {feat_name}: resume skip (validated output exists)")
            return task_dir

        done_path.unlink(missing_ok=True)
        _feature_output_dirs(task_dir)

        c_fa1, c_fa2, dn_ok = _materialize_chunk_inputs(cid, feat_name)
        task_prefix = _task_prefix(feat_name, cid)
        task_cfg = replace(config, outdir=Path(task_dir), prefix=task_prefix)

        feats_df, feat_meta = _run_features_on_fasta(
            config=task_cfg,
            fasta1=c_fa1,
            fasta2=c_fa2,
            dnashape_eligible=dn_ok,
            dependency_errors=dependency_errors,
            motif_db_paths=motif_db_paths,
            deepbind_assets=deepbind_assets,
            progress=progress,
            progress_index_offset=cid * len(chunked_feature_names) + feature_index[feat_name],
            feature_names=[feat_name],
        )
        task_feat_path = _task_feature_table(task_dir, feat_name, cid)
        task_feat_path.parent.mkdir(parents=True, exist_ok=True)
        _atomic_to_csv(feats_df, task_feat_path, sep="	", index=False)
        _write_json(task_dir / f"{task_prefix}.feature_meta.json", feat_meta)
        _write_table_status(
            task_dir / f"{task_prefix}.STATUS.json",
            table_path=task_feat_path,
            expected_rows=int(_feature_chunk(feat_name, cid)["row_end"]) - int(_feature_chunk(feat_name, cid)["row_start"]) + 1,
        )
        ok, reason, info = _feature_chunk_validation_info(cdir, feat_name, cid)

        if not ok:
            done_path.unlink(missing_ok=True)

            _append_chunk_status(chunk_status_path, {
                "prefix": config.prefix,
                "feature": feat_name,
                "chunk": f"{cid:04d}",
                "event": "VALIDATION_FAILED",
                "state": "FAILED",
                "output_exists": info.get("exists", ""),
                "n_rows": info.get("n_rows", ""),
                "n_cols": info.get("n_cols", ""),
                "expected_rows": info.get("expected_rows", ""),
                "expected_cols": info.get("expected_cols", ""),
                "message": reason,
            })

            raise RuntimeError(
                f"Local chunk output validation failed: "
                f"chunk={cid:04d} feature={feat_name} "
                f"table={task_feat_path} reason={reason}"
            )

        done_path.write_text("done\n")

        _append_chunk_status(chunk_status_path, {
            "prefix": config.prefix, "feature": feat_name, "chunk": f"{cid:04d}",
            "event": "DONE", "state": "COMPLETED", "output_exists": info.get("exists", ""),
            "n_rows": info.get("n_rows", ""), "n_cols": info.get("n_cols", ""),
            "expected_rows": info.get("expected_rows", ""), "expected_cols": info.get("expected_cols", ""),
            "message": reason,
        })
        return task_dir

    # Round-robin task list preserves cross-feature parallelism while allowing
    # each feature to have a different number of chunks.
    tasks: List[Tuple[int, str]] = []
    max_feature_chunks = max((len(feature_chunks.get(feat_name, [])) for feat_name in chunked_feature_names), default=0)
    for cid in range(max_feature_chunks):
        for feat_name in chunked_feature_names:
            if cid < len(feature_chunks.get(feat_name, [])):
                tasks.append((cid, feat_name))

    if merge_only and chunk_id is not None:
        raise RuntimeError(
            "--merge-only cannot be combined with --chunk-id"
        )

    if chunk_id is not None:
        cid = int(chunk_id)
        ran_any = False
        for feat_name in chunked_feature_names:
            if cid < len(feature_chunks.get(feat_name, [])):
                run_one_chunk_feature(cid, feat_name)
                ran_any = True
        if not ran_any:
            log.error("--chunk-id %s is out of range for all selected features", cid)
            return 2
        if progress is not None:
            progress.summary(status="DONE")
        return 0

    if merge_only:
        log.info(
            "Merge-only mode: skipping feature execution; "
            "validating existing chunk tables before finalization."
        )

        if progress is not None:
            progress.note(
                "MERGE_ONLY: feature execution skipped"
            )

    elif executor == "local":
        from concurrent.futures import ThreadPoolExecutor, as_completed

        if jobs <= 0:
            jobs = min(8, os.cpu_count() or 1)

        try:
            with ThreadPoolExecutor(max_workers=jobs) as ex:
                futs = {ex.submit(run_one_chunk_feature, cid, feat_name): (cid, feat_name) for cid, feat_name in tasks}
                for fut in as_completed(futs):
                    _ = fut.result()
        except Exception as e:
            log.warning("Local parallel execution failed (%s). Falling back to serial.", e)
            for cid, feat_name in tasks:
                run_one_chunk_feature(cid, feat_name)

    elif executor == "slurm":
        max_jobs = int(getattr(config, "slurm_max_jobs", 100) or 100)
        poll_every = int(getattr(config, "slurm_poll_every", 15) or 15)
        repo_root = Path(__file__).resolve().parents[1]

        active: Dict[str, Dict[str, Any]] = {}
        pending: List[Tuple[int, str]] = list(tasks)
        attempts: Dict[Tuple[int, str], int] = {}
        max_retries = int(getattr(config, "slurm_max_retries", 1) or 0)
        retry_states = _retry_state_set(config)
        submission_gate = SubmissionBackpressure(BackpressureSettings.from_env())
        stderr_wait = stderr_wait_seconds()
        shared_roots = (Path(config.asset_dir), outdir, repo_root, Path(sys.prefix))

        def _submit_one_task_to_slurm(cid: int, feat_name: str) -> bool:
            ch = _feature_chunk(feat_name, cid)
            cdir = Path(ch["dir"])
            cdir.mkdir(parents=True, exist_ok=True)
            task_dir = cdir
            task_dir.mkdir(parents=True, exist_ok=True)

            done_path = feature_done_marker(cdir, feat_name)
            if resume and _feature_chunk_output_valid(cdir, feat_name, cid):
                log.info("Chunk %04d feature %s already done; skipping Slurm submit (resume).", cid, feat_name)
                ok, reason, info = _feature_chunk_validation_info(cdir, feat_name, cid)
                _append_chunk_status(chunk_status_path, {
                    "prefix": config.prefix, "feature": feat_name, "chunk": f"{cid:04d}",
                    "event": "RESUME_SKIP", "state": "VALIDATED", "output_exists": info.get("exists", ""),
                    "n_rows": info.get("n_rows", ""), "n_cols": info.get("n_cols", ""),
                    "expected_rows": info.get("expected_rows", ""), "expected_cols": info.get("expected_cols", ""),
                    "message": reason,
                })
                if progress is not None:
                    progress.note(f"Chunk {cid:04d} feature {feat_name}: resume skip (validated output exists)")
                return False

            done_path.unlink(missing_ok=True)
            _feature_output_dirs(task_dir)

            task_prefix = _task_prefix(feat_name, cid)
            stdout_path = (task_dir / f"{task_prefix}.%j.slurm.out").resolve()
            stderr_path = (task_dir / f"{task_prefix}.%j.slurm.err").resolve()
            c_fa1, c_fa2, dn_ok = _materialize_chunk_inputs(cid, feat_name)
            cfg_path = _write_slurm_child_config(
                config=config,
                cid=cid,
                feat_name=feat_name,
                task_outdir=task_dir,
                task_prefix=task_prefix,
                chunk_fasta1=c_fa1,
                chunk_fasta2=c_fa2,
                dnashape_eligible=dn_ok,
                motif_db_paths=motif_db_paths if feat_name == "fimo" else None,
                deepbind_assets=deepbind_assets if feat_name == "deepbind" else None,
            )
            wrapped_cmd = _build_slurm_child_wrap_cmd(cfg_path, repo_root=repo_root)
            feat_tag = re.sub(r"[^A-Za-z0-9]+", "-", feat_name)[:20] or "feat"
            job_name = f"seqfeat_{config.prefix}_{feat_tag}_c{cid:04d}"

            child_sbatch_args_effective = _feature_sbatch_args(config, feat_name)
            job_id = _submit_sbatch(
                wrapped_cmd=wrapped_cmd,
                job_name=job_name,
                stdout_path=stdout_path,
                stderr_path=stderr_path,
                extra_args=child_sbatch_args_effective,
                workdir=repo_root,
                defer_on_qos=True,
            )

            stdout_path = Path(str(stdout_path).replace("%j", job_id))
            stderr_path = Path(str(stderr_path).replace("%j", job_id))
            attempt = int(attempts.get((cid, feat_name), 0)) + 1
            attempts[(cid, feat_name)] = attempt
            active[job_id] = {
                "cid": cid,
                "feat_name": feat_name,
                "task_dir": task_dir,
                "task_prefix": task_prefix,
                "stdout": stdout_path,
                "stderr": stderr_path,
                "attempt": attempt,
            }
            _append_chunk_status(chunk_status_path, {
                "prefix": config.prefix, "feature": feat_name, "chunk": f"{cid:04d}",
                "job_id": job_id, "attempt": attempt, "event": "SUBMIT", "state": "SUBMITTED",
                "stdout_path": str(stdout_path), "stderr_path": str(stderr_path),
                "sbatch_args_effective": child_sbatch_args_effective,
            })
            log.info("Submitted Slurm chunk-feature job: chunk=%04d feature=%s job_id=%s attempt=%s", cid, feat_name, job_id, attempt)
            if progress is not None:
                progress.note(f"Chunk {cid:04d} feature {feat_name}: submitted Slurm job {job_id}")
            return True

        while pending or active:
            submitted_this_round = False
            while (pending and len(active) < max_jobs and submission_gate.ready()
                   and not any(meta.get("stderr_wait_logged") for meta in active.values())):
                submit_idx = None
                for i, (cid, feat_name) in enumerate(pending):
                    feature_limit = _feature_resource_int(config, str(feat_name), "max_inflight", max_jobs)
                    active_for_feature = sum(1 for m in active.values() if str(m.get("feat_name")) == str(feat_name))
                    if active_for_feature < feature_limit:
                        submit_idx = i
                        break
                if submit_idx is None:
                    break
                cid, feat_name = pending.pop(submit_idx)
                try:
                    did_submit = _submit_one_task_to_slurm(cid, feat_name)
                except SubmissionDeferred as exc:
                    # Not a child failure: retain the task, no job ID or
                    # execution attempt exists. Poll active jobs below.
                    pending.insert(submit_idx, (cid, feat_name))
                    try:
                        delay = submission_gate.defer(exc)
                    except RuntimeError as exhausted:
                        _append_chunk_status(chunk_status_path, {
                            "prefix": config.prefix, "feature": feat_name, "chunk": f"{cid:04d}",
                            "event": "SUBMIT_DEFER_EXHAUSTED", "state": "SUBMISSION_REJECTED",
                            "message": str(exhausted),
                        })
                        raise
                    message = f"QoS submission deferred {delay:.1f}s; {exc}"
                    _append_chunk_status(chunk_status_path, {
                        "prefix": config.prefix, "feature": feat_name, "chunk": f"{cid:04d}",
                        "event": "SUBMIT_DEFER", "state": "SUBMISSION_REJECTED",
                        "message": message,
                    })
                    log.warning("SLURM_SUBMIT_DEFER chunk=%04d feature=%s %s", cid, feat_name, message)
                    if progress is not None:
                        progress.note(f"Chunk {cid:04d} feature {feat_name}: {message}")
                    break
                if did_submit:
                    submission_gate.accepted()
                submitted_this_round = submitted_this_round or did_submit

            if not active:
                if pending and not submitted_this_round:
                    delay = submission_gate.remaining_delay()
                    time.sleep(min(max(1, poll_every), delay) if delay else max(1, poll_every))
                continue

            sleep_for = float(max(1, poll_every))
            for meta in active.values():
                if meta.get("stderr_wait_logged") and "terminal_result" in meta:
                    remaining = stderr_wait - (time.monotonic() - meta["terminal_result"][3])
                    sleep_for = min(sleep_for, max(0.0, remaining))
            if sleep_for:
                time.sleep(sleep_for)

            finished_job_ids: List[str] = []
            for job_id, meta in list(active.items()):
                cid = int(meta["cid"])
                feat_name = str(meta["feat_name"])
                cdir = Path(_feature_chunk(feat_name, cid)["dir"])
                stdout_path = Path(meta["stdout"])
                stderr_path = Path(meta["stderr"])
                if "terminal_result" not in meta:
                    state, exit_code, is_terminal = _slurm_job_status(job_id)
                    if not is_terminal:
                        continue
                    acct = _slurm_job_accounting(str(job_id))
                    if acct.get("state"):
                        state = acct.get("state") or state
                    if acct.get("exit_code"):
                        exit_code = acct.get("exit_code") or exit_code
                    if state not in SLURM_TERMINAL_STATES:
                        continue
                    # The job really ended. Record this before applying the test hook.
                    current_lifecycle().terminal(str(job_id), str(state))
                    state, exit_code, is_terminal = _test_override_slurm_terminal_state(
                        config=config, cdir=cdir, feat_name=feat_name, cid=cid,
                        job_id=str(job_id), state=state, exit_code=exit_code,
                    )
                    meta["terminal_result"] = (state, exit_code, acct, time.monotonic())
                else:
                    state, exit_code, acct, _ = meta["terminal_result"]

                if state != "COMPLETED":
                    state_key = str(state or "").upper().split("+")[0].split(" ")[0]
                    recommendation = _feature_aware_slurm_recommendation(feat_name, str(state), str(exit_code))
                    diagnosis = diagnose_failure(str(state), exit_code, stderr_path, shared_roots=shared_roots)
                    failure_class = diagnosis.classification
                    waited = time.monotonic() - meta["terminal_result"][3]
                    if diagnosis.waitable and waited < stderr_wait:
                        # Do not sleep here or re-poll this terminal job. Other
                        # jobs continue through the same scheduler iteration.
                        if not meta.get("stderr_wait_logged"):
                            meta["stderr_wait_logged"] = True
                            message = f"Waiting up to {stderr_wait}s for stderr; {diagnosis.evidence}"
                            _append_chunk_status(chunk_status_path, {
                                "prefix": config.prefix, "feature": feat_name, "chunk": f"{cid:04d}",
                                "job_id": job_id, "attempt": meta.get("attempt", ""), "event": "STDERR_WAIT",
                                "state": state, "exit_code": exit_code, "stderr_path": str(stderr_path),
                                "message": message,
                            })
                            log.warning("SLURM_STDERR_WAIT job=%s %s", job_id, message)
                        continue
                    diagnostic_message = (
                        f"stderr_status={diagnosis.stderr_status}; visibility_wait={waited:.1f}s; "
                        f"{diagnosis.evidence}"
                    )
                    if failure_class == "transient_shared_filesystem":
                        recommendation = ("Possible shared-filesystem visibility failure; retry within budget. "
                                          "If repeated, check the exact asset/path and compute-node mount.")

                    retryable_by_default = (
                        _is_recoverable_slurm_state(str(state))
                        or failure_class == "transient_shared_filesystem"
                    )

                    attempt = int(
                        meta.get(
                            "attempt",
                            attempts.get((cid, feat_name), 1),
                        )
                    )

                    retry_allowed = (
                        (
                            state_key in retry_states
                            or failure_class == "transient_shared_filesystem"
                        )
                        and attempt <= max_retries
                    )

                    retry_decision = (
                        "retry"
                        if retry_allowed
                        else "stop"
                    )

                    if failure_class == "transient_shared_filesystem":
                        retry_decision = (
                            "retry_transient_shared_filesystem"
                            if retry_allowed
                            else "stop_retry_exhausted"
                        )

                    elif (
                        not retryable_by_default
                        and state_key in retry_states
                    ):
                        retry_decision = (
                            "retry_configured_nondefault"
                            if retry_allowed
                            else "stop_nondefault_retry_exhausted"
                        )

                    _log_child_slurm_failure(
                        chunk_id=f"{cid:04d}",
                        feature_name=feat_name,
                        job_id=str(job_id),
                        state=str(state),
                        exit_code=str(exit_code),
                        stdout_path=stdout_path,
                        stderr_path=stderr_path,
                        recommendation=recommendation,
                        failure_class=failure_class,
                        retryable=retry_allowed,
                        tail_lines=200,
                    )
                    base_status_row = {
                        "prefix": config.prefix, "feature": feat_name, "chunk": f"{cid:04d}",
                        "job_id": job_id, "attempt": attempt, "state": state,
                        "exit_code": exit_code,
                        "elapsed": acct.get("elapsed", ""), "maxrss": acct.get("maxrss", ""),
                        "totalcpu": acct.get("totalcpu", ""), "alloccpus": acct.get("alloccpus", ""),
                        "reqmem": acct.get("reqmem", ""), "nodelist": acct.get("nodelist", ""),
                        "failure_class": failure_class, "retryable": retry_allowed,
                        "retry_decision": retry_decision,
                        "retry_next_attempt": attempt + 1 if retry_allowed else "",
                        "stdout_path": str(stdout_path), "stderr_path": str(stderr_path),
                        "recommended_action": recommendation,
                        "message": diagnostic_message,
                    }
                    fail_row = dict(base_status_row)
                    fail_row["event"] = "FAIL"
                    _append_chunk_status(chunk_status_path, fail_row)

                    if retry_allowed:
                        _invalidate_feature_chunk_for_retry(
                            cdir,
                            feat_name,
                            cid,
                            reason=f"state={state}; job_id={job_id}; next_attempt={attempt + 1}",
                        )
                        retry_row = dict(base_status_row)
                        retry_row["event"] = "RETRY"
                        retry_row["output_exists"] = False
                        retry_row["n_rows"] = ""
                        retry_row["n_cols"] = ""
                        retry_row["expected_rows"] = ""
                        retry_row["expected_cols"] = ""
                        retry_row["message"] = f"Requeueing chunk after state={state}; invalidated stale outputs; next_attempt={attempt + 1}; retry_budget={max_retries}; {diagnostic_message}"
                        _append_chunk_status(chunk_status_path, retry_row)
                        log.warning(
                            "Retrying recoverable Slurm child job: chunk=%04d feature=%s old_job_id=%s state=%s attempt=%s/%s recommendation=%s",
                            cid, feat_name, job_id, state, attempt, max_retries + 1, recommendation,
                        )
                        if progress is not None:
                            progress.note(f"Chunk {cid:04d} feature {feat_name}: RETRY after {state} next_attempt={attempt + 1} recommendation={recommendation}")
                        pending.append((cid, feat_name))
                        finished_job_ids.append(job_id)
                        continue

                    terminal_row = dict(base_status_row)
                    terminal_row["event"] = "STOP"
                    terminal_row["message"] = f"No retry will be attempted; inspect stdout/stderr and adjust resources or code. {diagnostic_message}"
                    _append_chunk_status(chunk_status_path, terminal_row)
                    raise RuntimeError(
                        f"Slurm child job {job_id} failed: chunk={cid:04d} "
                        f"feature={feat_name} state={state} exit_code={exit_code} "
                        f"failure_class={failure_class} retry_decision={retry_decision} "
                        f"stderr={stderr_path} stdout={stdout_path} recommendation={recommendation}; {diagnostic_message}"
                    )

                task_dir = Path(meta["task_dir"])
                task_prefix = str(meta["task_prefix"])
                expected_table = _task_feature_table(task_dir, feat_name, cid)

                table_wait_seconds = 30
                table_wait_step = 2
                found = expected_table.exists()
                if not found:
                    for _ in range(table_wait_seconds // table_wait_step):
                        time.sleep(table_wait_step)
                        if expected_table.exists():
                            found = True
                            break

                if not found:
                    raise RuntimeError(
                        f"Slurm child job {job_id} finished but expected output table was not found after waiting {table_wait_seconds}s: "
                        f"chunk={cid:04d} feature={feat_name} expected_table={expected_table} stderr={stderr_path}"
                    )

                _write_table_status(
                    cdir / f"{_task_prefix(feat_name, cid)}.STATUS.json",
                    table_path=expected_table,
                    expected_rows=int(_feature_chunk(feat_name, cid)["row_end"]) - int(_feature_chunk(feat_name, cid)["row_start"]) + 1,
                )
                ok, reason, info = _feature_chunk_validation_info(cdir, feat_name, cid)
                if not ok:
                    raise RuntimeError(
                        f"Slurm child job {job_id} completed but output validation failed: "
                        f"chunk={cid:04d} feature={feat_name} table={expected_table} "
                        f"reason={reason} observed_rows={info.get('n_rows')} expected_rows={info.get('expected_rows')} "
                        f"observed_cols={info.get('n_cols')} expected_cols={info.get('expected_cols')}"
                    )
                feature_done_marker(cdir, feat_name).write_text("done\n")
                _append_chunk_status(chunk_status_path, {
                    "prefix": config.prefix, "feature": feat_name, "chunk": f"{cid:04d}",
                    "job_id": job_id, "attempt": meta.get("attempt", ""), "event": "DONE", "state": "COMPLETED",
                    "exit_code": exit_code, "output_exists": info.get("exists", ""),
                    "elapsed": acct.get("elapsed", ""), "maxrss": acct.get("maxrss", ""),
                    "totalcpu": acct.get("totalcpu", ""), "alloccpus": acct.get("alloccpus", ""),
                    "reqmem": acct.get("reqmem", ""), "nodelist": acct.get("nodelist", ""),
                    "n_rows": info.get("n_rows", ""), "n_cols": info.get("n_cols", ""),
                    "expected_rows": info.get("expected_rows", ""), "expected_cols": info.get("expected_cols", ""),
                    "stdout_path": str(stdout_path), "stderr_path": str(stderr_path), "message": reason,
                })

                log.info(
                    "Slurm chunk-feature job complete: chunk=%04d feature=%s job_id=%s table=%s",
                    cid,
                    feat_name,
                    job_id,
                    expected_table,
                )
                if progress is not None:
                    progress.note(f"Chunk {cid:04d} feature {feat_name}: completed Slurm job {job_id}")
                finished_job_ids.append(job_id)

            for job_id in finished_job_ids:
                active.pop(job_id, None)

    else:
        for cid, feat_name in tasks:
            run_one_chunk_feature(cid, feat_name)

    if not merge_only:
        for feat_name in chunked_feature_names:
            for ch in feature_chunks.get(feat_name, []):
                cdir = Path(ch["dir"])
                if feature_done_marker(cdir, feat_name).exists():
                    chunk_done_marker(cdir).write_text("done\n")

    # If requested, hand off final merge/finalization to a separate Slurm job.
    # This must happen after all child chunk-feature jobs have completed, but
    # before any in-process merge is attempted by the wrapper.  Previously this
    # path only triggered when --no-final-merge was also set, so a plain
    # --submit-merge-job run still merged inside the wrapper.
    if submit_merge_job and not merge_only:
        if executor != "slurm":
            log.warning("--submit-merge-job was requested with executor=%s; submitting merge job anyway.", executor)

        # v3.1: submit one independent FIMO-sig Slurm job per FIMO chunk.
        # All jobs are ordinary sbatch jobs (not an array).  The final merge
        # depends on every submitted postprocess job via afterok:id1:id2:... .
        fimo_post_jobs: List[tuple[int, str]] = []
        if executor == "slurm" and "fimo" in chunked_feature_names and motif_dbs:
            fimo_post_jobs = _submit_fimo_postprocess_jobs(
                config=config,
                outdir=outdir,
                fimo_chunks=feature_chunks.get("fimo", []),
                motif_dbs=motif_dbs,
                expected_motifs_by_db=expected_motifs_by_db,
            )
            post_args = _fimo_postprocess_sbatch_args(config)
            for cid, job_id in fimo_post_jobs:
                _append_chunk_status(chunk_status_path, {
                    "prefix": config.prefix,
                    "feature": "__fimo_sig_postprocess__",
                    "chunk": f"{cid:04d}",
                    "job_id": job_id,
                    "attempt": 1,
                    "event": "FIMO_SIG_JOB_SUBMIT",
                    "state": "SUBMITTED",
                    "stdout_path": "",
                    "stderr_path": "",
                    "sbatch_args_effective": post_args,
                    "message": "independent_job",
                })
            if fimo_post_jobs:
                job_ids = [job_id for _, job_id in fimo_post_jobs]
                log.info("Submitted %d independent FIMO-sig postprocess Slurm jobs: %s",
                         len(job_ids), ",".join(job_ids))
                if progress is not None:
                    progress.note(f"FIMO_SIG_JOBS_SUBMIT n={len(job_ids)}")

        fimo_post_dependency = ":".join(job_id for _, job_id in fimo_post_jobs) if fimo_post_jobs else None
        merge_job_id = _submit_slurm_merge_job(
            config,
            outdir,
            chunked_feature_names,
            dependency_job_id=fimo_post_dependency,
        )
        merge_sbatch_args_effective = _merge_sbatch_args(config, chunked_feature_names)
        _append_chunk_status(chunk_status_path, {
            "prefix": config.prefix,
            "feature": "__merge__",
            "chunk": "",
            "job_id": merge_job_id,
            "attempt": 1,
            "event": "MERGE_SUBMIT",
            "state": "SUBMITTED",
            "stdout_path": str((outdir / "slurm" / "merge" / f"{config.prefix}.merge.%j.out").resolve()),
            "stderr_path": str((outdir / "slurm" / "merge" / f"{config.prefix}.merge.%j.err").resolve()),
            "sbatch_args_effective": merge_sbatch_args_effective,
            "message": f"afterok={fimo_post_dependency}" if fimo_post_dependency else "",
        })
        log.info(
            "Submitted separate SeqFeat merge/finalize Slurm job: job_id=%s dependency=%s",
            merge_job_id, fimo_post_dependency or "none",
        )
        log.info("Wrapper exiting without in-process final merge because --submit-merge-job is enabled.")
        if progress is not None:
            progress.note(f"MERGE_SUBMIT job_id={merge_job_id} afterok={fimo_post_dependency or 'none'}")
            progress.summary(status="MERGE_SUBMITTED")
        current_lifecycle().handoff({merge_job_id, *(job_id for _, job_id in fimo_post_jobs)})
        return 0

    if no_final_merge and not merge_only:
        log.info("--no-final-merge enabled: skipping final in-wrapper merge/write.")
        if progress is not None:
            progress.note("MERGE_SKIPPED no_final_merge=true")
            progress.summary(status="DONE_NO_FINAL_MERGE")
        return 0

    expected_seq_ids = _read_seq_ids_from_fasta(fasta1_path) if fasta1_path else []

    if not expected_seq_ids:
        if fmt1 == "fasta" and rec1_s is not None:
            expected_seq_ids = [str(r.name) for r in rec1_s]
        elif fmt1 in {"bed", "vcf_tsv"} and df1_s is not None:
            expected_seq_ids = [
                str(name).split()[0]
                for name in df1_s["name"]
            ]

    if len(expected_seq_ids) != n_records:
        raise RuntimeError(
            "Sequence ID backbone size mismatch: "
            f"expected={n_records} observed={len(expected_seq_ids)}"
        )

    if len(set(expected_seq_ids)) != len(expected_seq_ids):
        raise RuntimeError("Duplicate sequence IDs in the run-level backbone")

    # ------------------------------------------------------------------
    # Streaming finalization setup
    # ------------------------------------------------------------------
    # Do NOT read all chunk feature tables into pandas here.  Each feature is
    # represented as one logical ordered TSV stream spanning its chunk files.
    # The actual horizontal merge happens after optional FIMO significant-hit
    # matrices are constructed.
    feature_stream_sources: list[StreamingTsvSource] = []
    merge_report_rows: list[Dict[str, Any]] = []

    for feat_name in chunked_feature_names:
        feat_paths: list[Path] = []
        expected_cols_for_feature: Optional[int] = None
        bad_chunks: list[str] = []

        deepbind_schema_required = (
            feat_name == "deepbind"
            and feat_name not in dependency_errors
        )

        deepbind_mode = (
            "paired"
            if (
                fmt1 == "vcf_tsv"
                or (fmt1 == "fasta" and config.mode == "paired")
            )
            else "single"
        )

        if deepbind_schema_required:
            if deepbind_assets is None:
                raise RuntimeError(
                    "Missing resolved DeepBind asset descriptor "
                    "during final integration"
                )

            expected_cols_for_feature = len(
                _expected_deepbind_chunk_header(
                    deepbind_assets,
                    deepbind_mode,
                )
            )

        for ch in feature_chunks.get(feat_name, []):
            cid = int(ch["chunk_id"])
            task_dir = Path(ch["dir"])
            table_path = _task_feature_table(task_dir, feat_name, cid)
            expected_rows = int(ch["row_end"]) - int(ch["row_start"]) + 1

            ok, reason, info = _validate_tsv_table(
                table_path,
                expected_rows=expected_rows,
                expected_cols=expected_cols_for_feature,
                require_seq_id=True,
            )
            if not ok:
                bad_chunks.append(f"chunk_{cid:04d}:{reason}")
                continue

            if deepbind_schema_required:
                schema_ok, schema_reason = _validate_deepbind_chunk_header(
                    table_path,
                    deepbind_assets,
                    deepbind_mode,
                )

                if not schema_ok:
                    bad_chunks.append(
                        f"chunk_{cid:04d}:{schema_reason}"
                    )
                    continue

            if expected_cols_for_feature is None:
                expected_cols_for_feature = int(info.get("n_cols") or 0)
            feat_paths.append(table_path)

        if bad_chunks:
            raise RuntimeError(
                f"Feature chunk validation failed before streaming merge for feature={feat_name}: "
                + ", ".join(bad_chunks[:20])
                + (" ..." if len(bad_chunks) > 20 else "")
            )

        if feat_paths:
            feature_stream_sources.append(
                build_streaming_source(
                    name=feat_name,
                    paths=feat_paths,
                )
            )
        else:
            merge_report_rows.append({
                "feature": feat_name,
                "status": "MISSING",
                "expected_rows": len(expected_seq_ids) if expected_seq_ids else n_records,
                "observed_rows": 0,
                "observed_columns": 0,
                "missing_vs_backbone": len(expected_seq_ids) if expected_seq_ids else n_records,
                "extra_vs_backbone": 0,
                "duplicated_seq_ids": 0,
                "join_type": "verified_ordered_stream",
                "path": "",
                "message": "no valid chunk tables found",
            })

    # Kept only so the legacy pandas-only finalization blocks below remain
    # inactive.  The current feature execution plan places all resolved
    # features on independent chunk grids (one_shot_feature_names is empty).
    merged_features: Optional[pd.DataFrame] = None

    if one_shot_feature_names and chunk_id is None:
        raise RuntimeError(
            "Streaming finalization currently requires all selected features to use the "
            "independent chunk grid; unexpected one-shot features: "
            + ",".join(one_shot_feature_names)
        )

    write_fimo_side_tables = bool(getattr(config, "write_fimo_side_tables", True))

    if write_fimo_side_tables and merged_features is not None:
        fimo_cols = ["seq_id"] + [c for c in merged_features.columns if c.startswith("fimo.")]
        if len(fimo_cols) > 1:
            df_sum = merged_features.loc[:, fimo_cols].copy()

            rename_map = {}
            for db in motif_dbs:
                db_slug = _slug(db)
                db_alias = _alias_db(db)
                for metric in ["n_hits", "min_pvalue", "min_qvalue", "max_score"]:
                    canonical_1 = f"fimo.input1.{db_slug}.{metric}"
                    canonical_2 = f"fimo.input2.{db_slug}.{metric}"
                    canonical_single = f"fimo.{db_slug}.{metric}"

                    alias_1 = f"fimo.input1.{db_alias}.{metric}"
                    alias_2 = f"fimo.input2.{db_alias}.{metric}"
                    alias_single = f"fimo.{db_alias}.{metric}"

                    if canonical_1 in df_sum.columns:
                        rename_map[canonical_1] = alias_1
                    if canonical_2 in df_sum.columns:
                        rename_map[canonical_2] = alias_2
                    if canonical_single in df_sum.columns:
                        rename_map[canonical_single] = alias_single

            df_sum = df_sum.rename(columns=rename_map)

            out_fimo_sum = outdir / f"{config.prefix}.fimo_summary.tsv"
            _atomic_to_csv(df_sum, out_fimo_sum, sep="\t", index=False)
            log.info("Wrote FIMO summary (aliases only): %s", out_fimo_sum)

    per_db_raw_out: Dict[tuple[str, str], Path] = {}
    per_db_sig_chunks: Dict[tuple[str, str], List[Path]] = {}
    fimo_internal_side_dir = outdir / ".out" / "fimo_internal_side_tables"

    if "fimo" in [f.lower() for f in resolved_features] and motif_dbs:
        if not write_fimo_side_tables:
            log.info(
                "Suppressing top-level FIMO side tables; chunk-local sparse FIMO "
                "aggregation, fixed-schema zero-fill, and final streaming merge remain enabled."
            )
        sides = ["input1", "input2"] if config.mode == "paired" else ["input1"]

        per_db_chunk_raw: Dict[tuple[str, str], List[Path]] = {
            (db, side): [] for db in motif_dbs for side in sides
        }
        per_db_sig_chunks = {
            (db, side): [] for db in motif_dbs for side in sides
        }
        fimo_raw_report_rows: list[Dict[str, Any]] = []
        fimo_raw_filter_dir = outdir / ".out" / "fimo_raw_by_db"
        fimo_sig_chunk_dir = outdir / ".out" / "fimo_sig_by_db"
        fimo_raw_filter_dir.mkdir(parents=True, exist_ok=True)
        fimo_sig_chunk_dir.mkdir(parents=True, exist_ok=True)
        fimo_internal_side_dir.mkdir(parents=True, exist_ok=True)

        def _read_fimo_table_for_merge(path: Path) -> pd.DataFrame:
            """Read either SeqFeat-normalized FIMO TSV or MEME FIMO text output."""
            path = Path(path)
            if not path.is_file():
                raise FileNotFoundError(f"Missing FIMO raw input: {path}")

            if path.stat().st_size == 0:
                raise RuntimeError(f"Zero-byte FIMO raw input: {path}")

            if path.name in {"fimo.tsv", "fimo.txt"}:
                from seqfeat.features.fimo import _parse_fimo_tsv

                df = _parse_fimo_tsv(path)

                if df.empty and len(df.columns) == 0:
                    return pd.DataFrame(columns=[
                        "motif_id", "motif_alt_id",
                        "sequence_name", "score", "q-value",
                    ])

                return df

            try:
                return pd.read_csv(path, sep="\t", engine="python")
            except (pd.errors.EmptyDataError, pd.errors.ParserError) as exc:
                raise RuntimeError(
                    f"Invalid FIMO raw table: {path}"
                ) from exc

        def _coerce_fimo_columns_for_sig_summary(df: pd.DataFrame) -> pd.DataFrame:
            """Coerce FIMO-like tables to the schema expected by FIMO sig summarization."""
            if df is None:
                raise RuntimeError("Invalid FIMO raw table: missing DataFrame")

            out = df.copy()
            rename: Dict[str, str] = {}
            for c in out.columns:
                key = str(c).strip().lstrip("#").strip().lower().replace(" ", "_").replace("-", "_")
                if key in {"pattern_name", "motif", "motif_name"} and "motif_id" not in out.columns:
                    rename[c] = "motif_id"
                elif key == "motif_id":
                    rename[c] = "motif_id"
                elif key in {"motif_alt_id", "motif_alt", "alt_id"}:
                    rename[c] = "motif_alt_id"
                elif key in {"sequence_name", "sequence", "seq_id"}:
                    rename[c] = "sequence_name"
                elif key == "score":
                    rename[c] = "score"
                elif key in {"q_value", "qvalue"}:
                    rename[c] = "q-value"
                elif key in {"p_value", "pvalue"}:
                    rename[c] = "p-value"
            if rename:
                out = out.rename(columns=rename)

            if "motif_alt_id" not in out.columns and "motif_id" in out.columns:
                out["motif_alt_id"] = out["motif_id"]

            needed = ["motif_id", "motif_alt_id", "sequence_name", "score", "q-value"]
            missing = [c for c in needed if c not in out.columns]

            if missing:
                raise RuntimeError(
                    f"Invalid FIMO raw schema: missing columns {missing}"
                )

            return out

        def _filter_fimo_rows_for_db(df: pd.DataFrame, db: str, db_slug: str, db_alias: str) -> pd.DataFrame:
            """Filter normalized FIMO rows to one motif DB when a DB column is present."""
            if df is None or df.empty:
                return df
            out = df.copy()
            db_tokens = {str(db).lower(), str(db_slug).lower(), str(db_alias).lower()}
            db_cols = [
                c for c in out.columns
                if str(c).lower() in {"motif_db", "motif_database", "database", "db", "source_db"}
            ]
            if db_cols:
                col = db_cols[0]
                vals = out[col].astype(str).str.lower().map(_slug)
                token_slugs = {_slug(x) for x in db_tokens}
                out = out[vals.isin(token_slugs)].copy()
            return out

        def _discover_fimo_raw_for_chunk(cdir: Path, chunk_prefix: str, db: str, side: str) -> tuple[Optional[pd.DataFrame], Optional[Path], str]:
            """Discover the best raw FIMO table for a FIMO chunk/db/side."""
            db_slug = _slug(db)
            db_alias = _alias_db(db)
            cdir = Path(cdir)

            normalized = cdir / ".out" / "fimo" / chunk_prefix / f"fimo.{side}.tsv"
            if normalized.exists():
                df = _read_fimo_table_for_merge(normalized)
                df = _filter_fimo_rows_for_db(df, db=db, db_slug=db_slug, db_alias=db_alias)
                df = _coerce_fimo_columns_for_sig_summary(df)
                return df, normalized, "normalized"

            direct_candidates = [
                cdir / ".out" / "fimo" / chunk_prefix / f"{chunk_prefix}.{side}.{db_slug}" / "fimo.tsv",
                cdir / ".out" / "fimo" / chunk_prefix / f"{chunk_prefix}.{side}.{db_slug}" / "fimo.txt",
                cdir / ".out" / "fimo" / f"{chunk_prefix}.fimo" / f"{chunk_prefix}.fimo.{side}.{db_slug}" / "fimo.tsv",
                cdir / ".out" / "fimo" / f"{chunk_prefix}.fimo" / f"{chunk_prefix}.fimo.{side}.{db_slug}" / "fimo.txt",
            ]
            for candidate in direct_candidates:
                if candidate.exists():
                    df = _coerce_fimo_columns_for_sig_summary(_read_fimo_table_for_merge(candidate))
                    return df, candidate, "direct"

            token_needles = [side.lower(), db_slug.lower()]
            for candidate in sorted(list(cdir.rglob("fimo.tsv")) + list(cdir.rglob("fimo.txt"))):
                candidate_s = str(candidate).lower()
                if all(x in candidate_s for x in token_needles):
                    df = _coerce_fimo_columns_for_sig_summary(_read_fimo_table_for_merge(candidate))
                    return df, candidate, "rglob"

            return None, None, "missing"

        # Authoritative per-side row backbones. FIMO chunks use the same row
        # ranges as the feature planner, so each significant-hit summary can be
        # generated independently without ever materializing a run-level matrix.
        seq_ids_by_side: Dict[str, list[str]] = {"input1": list(expected_seq_ids)}
        if config.mode == "paired":
            if fmt1 == "vcf_tsv":
                input2_ids = list(expected_seq_ids)
            else:
                input2_ids = _read_seq_ids_from_fasta(fasta2_path) if fasta2_path else []
            if len(input2_ids) != len(expected_seq_ids):
                raise RuntimeError(
                    "Paired FIMO streaming aggregation requires equal input1/input2 row counts: "
                    f"input1={len(expected_seq_ids)} input2={len(input2_ids)}"
                )
            seq_ids_by_side["input2"] = input2_ids

        q_cutoff = float(getattr(config, "fimo_q_cutoff", FIMO_QVALUE_CUTOFF_DEFAULT))
        expected_fimo_chunks = len(feature_chunks.get("fimo", []))

        precomputed_expected = _fimo_sig_expected_paths(
            config=config,
            outdir=outdir,
            fimo_chunks=feature_chunks.get("fimo", []),
            motif_dbs=motif_dbs,
        )
        from seqfeat.fimo_postprocess import validate_manifest_chunk_cache

        all_sig_precomputed = False

        if precomputed_expected and all(
            p.is_file() and p.stat().st_size > 0
            for p in precomputed_expected
        ):
            cache_manifest = _write_fimo_postprocess_manifest(
                config=config,
                outdir=outdir,
                fimo_chunks=feature_chunks.get("fimo", []),
                motif_dbs=motif_dbs,
                expected_motifs_by_db=expected_motifs_by_db,
            )

            all_sig_precomputed = all(
                validate_manifest_chunk_cache(
                    cache_manifest, int(ch["chunk_id"])
                )
                for ch in feature_chunks.get("fimo", [])
            )

            if not all_sig_precomputed:
                log.warning(
                    "Precomputed FIMO-sig cache failed integrity validation; "
                    "reconstructing from raw FIMO results."
                )

        if all_sig_precomputed:
            log.info(
                "Using precomputed per-chunk FIMO-sig tables from Slurm postprocess jobs; "
                "serial FIMO reconstruction is skipped."
            )
            for ch in feature_chunks.get("fimo", []):
                cid = int(ch["chunk_id"])
                for db in motif_dbs:
                    db_alias = _alias_db(db)
                    for side in sides:
                        sig_chunk_path = (
                            fimo_sig_chunk_dir
                            / f"{config.prefix}.fimo_{db_alias}_sig_hits_score.{side}.chunk_{cid:04d}.tsv"
                        )
                        per_db_sig_chunks[(db, side)].append(sig_chunk_path)
        else:
            for ch in feature_chunks.get("fimo", []):
                cid = int(ch["chunk_id"])
                cdir = Path(ch["dir"])
                chunk_prefix = f"{config.prefix}.fimo.chunk_{cid:04d}"
                row_start = int(ch["row_start"])
                row_end = int(ch["row_end"])

                for db in motif_dbs:
                    db_alias = _alias_db(db)
                    expected_motifs = expected_motifs_by_db.get(db) or []
                    for side in sides:
                        df_raw, source_path, source_kind = _discover_fimo_raw_for_chunk(
                            cdir, chunk_prefix, db, side
                        )

                        filtered_path = (
                            fimo_raw_filter_dir
                            / f"{config.prefix}.fimo_{db_alias}.{side}.chunk_{cid:04d}.tsv"
                        )
                        if df_raw is None:
                            raise RuntimeError(
                                "Missing FIMO computational result: "
                                f"chunk={cid:04d} db={db} side={side} "
                                f"directory={cdir}"
                            )

                        status = "MISSING"
                        n_rows: Any = ""
                        n_cols: Any = ""
                        message = "no normalized or raw FIMO table found for this chunk/db/side"

                        if df_raw is not None:
                            _atomic_to_csv(df_raw, filtered_path, sep="\t", index=False)
                            per_db_chunk_raw[(db, side)].append(filtered_path)
                            status = "OK"
                            n_rows = int(df_raw.shape[0])
                            n_cols = int(df_raw.shape[1])
                            message = ""

                        chunk_seq_ids = seq_ids_by_side[side][row_start : row_end + 1]
                        expected_rows = row_end - row_start + 1
                        if len(chunk_seq_ids) != expected_rows:
                            raise RuntimeError(
                                "FIMO chunk backbone slice has unexpected size: "
                                f"chunk={cid:04d} side={side} expected={expected_rows} "
                                f"observed={len(chunk_seq_ids)}"
                            )

                        sig_chunk_path = (
                            fimo_sig_chunk_dir
                            / f"{config.prefix}.fimo_{db_alias}_sig_hits_score.{side}.chunk_{cid:04d}.tsv"
                        )
                        summarize_fimo_sig_hits_sparse(
                            raw_fimo_db_tsv=filtered_path,
                            out_sig_tsv=sig_chunk_path,
                            db_alias=db_alias,
                            q_cutoff=q_cutoff,
                            expected_motifs=expected_motifs,
                            seq_ids=chunk_seq_ids,
                            safe_col_token=_safe_col_token,
                        )
                        per_db_sig_chunks[(db, side)].append(sig_chunk_path)

                        fimo_raw_report_rows.append({
                            "motif_db": db_alias,
                            "side": side,
                            "chunk": f"{cid:04d}",
                            "status": status,
                            "source_kind": source_kind,
                            "source_path": str(source_path) if source_path is not None else "",
                            "filtered_path": str(filtered_path) if df_raw is not None else "",
                            "n_rows": n_rows,
                            "n_cols": n_cols,
                            "message": message,
                        })

                        # Release the chunk DataFrame before discovering/summarizing
                        # the next chunk. The significant-hit helper itself retains
                        # only sparse significant observations for one chunk.
                        del df_raw

        # Concatenated raw/significant FIMO tables are user-facing side outputs
        # only. They are no longer prerequisites for final feature generation.
        for db in motif_dbs:
            db_alias = _alias_db(db)
            for side in sides:
                raw_list = per_db_chunk_raw.get((db, side), [])
                sig_list = per_db_sig_chunks.get((db, side), [])
                observed_raw_chunks = len(raw_list)
                missing_raw_chunks = max(0, expected_fimo_chunks - observed_raw_chunks)

                out_db_raw: Optional[Path] = None
                if write_fimo_side_tables and raw_list:
                    if config.mode == "paired":
                        out_db_raw = outdir / f"{config.prefix}.fimo_{db_alias}.{side}.tsv"
                    else:
                        out_db_raw = outdir / f"{config.prefix}.fimo_{db_alias}.tsv"
                    _concat_tsvs(out_db_raw, raw_list)
                    per_db_raw_out[(db, side)] = out_db_raw
                    log.info("Wrote per-DB FIMO raw TSV: %s", out_db_raw)

                if write_fimo_side_tables and sig_list:
                    if config.mode == "paired":
                        out_sig = outdir / f"{config.prefix}.fimo_{db_alias}_sig_hits_score.{side}.tsv"
                    else:
                        out_sig = outdir / f"{config.prefix}.fimo_{db_alias}_sig_hits_score.tsv"
                    _concat_tsvs(out_sig, sig_list)
                    log.info("Wrote per-DB FIMO significant hit summary: %s", out_sig)

                fimo_raw_report_rows.append({
                    "motif_db": db_alias,
                    "side": side,
                    "chunk": "ALL",
                    "status": "OK" if missing_raw_chunks == 0 else ("MISSING" if not raw_list else "PARTIAL"),
                    "source_kind": "summary",
                    "source_path": "",
                    "filtered_path": str(out_db_raw) if out_db_raw is not None else "",
                    "n_rows": "",
                    "n_cols": "",
                    "expected_chunks": expected_fimo_chunks,
                    "observed_raw_chunks": observed_raw_chunks,
                    "missing_raw_chunks": missing_raw_chunks,
                    "message": "" if missing_raw_chunks == 0 else "some FIMO chunks were missing raw TSVs; zero-filled sig chunks were emitted",
                })

        if fimo_raw_report_rows:
            report_cols = [
                "motif_db", "side", "chunk", "status", "source_kind", "source_path",
                "filtered_path", "n_rows", "n_cols", "expected_chunks",
                "observed_raw_chunks", "missing_raw_chunks", "message",
            ]
            report = pd.DataFrame(fimo_raw_report_rows)
            for c in report_cols:
                if c not in report.columns:
                    report[c] = ""
            if write_fimo_side_tables:
                out_fimo_raw_report = outdir / f"{config.prefix}.fimo_raw_merge_report.tsv"
            else:
                out_fimo_raw_report = fimo_internal_side_dir / f"{config.prefix}.fimo_raw_merge_report.internal.tsv"
            _atomic_to_csv(report.loc[:, report_cols], out_fimo_raw_report, sep="\t", index=False)
            log.info("Wrote FIMO raw merge report: %s", out_fimo_raw_report)

    # ------------------------------------------------------------------
    # Streaming run-level final merge
    # ------------------------------------------------------------------
    # Add the internally constructed per-DB FIMO significant-hit matrices as
    # additional logical feature sources.  Renaming is header-only; their data
    # are not loaded into pandas.
    for (db, side), sig_paths in per_db_sig_chunks.items():
        sig_paths = [Path(p) for p in sig_paths if Path(p).exists()]
        if not sig_paths:
            continue

        sig_header = read_tsv_header(sig_paths[0])
        rename: dict[str, str] = {}
        for c in sig_header:
            if c == "seq_id":
                continue
            if config.mode == "paired":
                if c.startswith("fimo_n_"):
                    rename[c] = f"fimo_sig.{side}.n_{c[len('fimo_n_') :]}"
                elif c.startswith("fimo_score_"):
                    rename[c] = f"fimo_sig.{side}.score_{c[len('fimo_score_') :]}"
                else:
                    rename[c] = f"fimo_sig.{side}.{c}"
            else:
                if c.startswith("fimo_n_"):
                    rename[c] = f"fimo_sig.n_{c[len('fimo_n_') :]}"
                elif c.startswith("fimo_score_"):
                    rename[c] = f"fimo_sig.score_{c[len('fimo_score_') :]}"
                else:
                    rename[c] = f"fimo_sig.{c}"

        feature_stream_sources.append(
            build_streaming_source(
                name=f"fimo_sig:{_alias_db(db)}:{side}",
                paths=sig_paths,
                rename=rename,
            )
        )

    expected_fimo_sig_cols: list[str] = []
    if (
        "fimo" in [f.lower() for f in resolved_features]
        and motif_dbs
        and motif_db_paths is not None
    ):
        expected_fimo_sig_cols = _expected_fimo_sig_columns_from_motif_dbs(
            motif_dbs=motif_dbs,
            motif_db_paths=motif_db_paths,
            mode=config.mode,
        )

    if feature_stream_sources:
        if not expected_seq_ids:
            raise RuntimeError(
                "Streaming final merge requires the run-level FASTA seq_id backbone; "
                "no expected sequence IDs were available."
            )
        if merge_report_rows:
            _raise_on_bad_merge_report(merge_report_rows)

        out_feat = outdir / f"{config.prefix}.features.tsv"
        out_feat_d = (
            outdir / f"{config.prefix}.features.diff.tsv"
            if config.mode == "paired"
            else None
        )

        final_header, diff_header, stream_report_rows = stream_merge_feature_tables(
            backbone_seq_ids=expected_seq_ids,
            sources=feature_stream_sources,
            out_features=out_feat,
            out_diff=out_feat_d,
            strict=config.strict,
            zero_columns=expected_fimo_sig_cols,
        )
        merge_report_rows.extend(stream_report_rows)
        _raise_on_bad_merge_report(merge_report_rows)

        _validate_final_table_or_raise(
            out_feat,
            expected_seq_ids=expected_seq_ids,
            expected_cols=len(final_header),
        )
        log.info(
            "Wrote and validated final features by verified TSV streaming: %s",
            out_feat,
        )

        merge_report_path = outdir / f"{config.prefix}.merge_report.tsv"
        _write_merge_report(merge_report_path, merge_report_rows)
        log.info("Wrote merge report: %s", merge_report_path)

        feature_schema_path = outdir / f"{config.prefix}.features.schema.tsv"
        _write_schema_manifest(feature_schema_path, final_header)
        log.info("Wrote feature schema: %s", feature_schema_path)

        if out_feat_d is not None and len(diff_header) > 1:
            _validate_final_table_or_raise(
                out_feat_d,
                expected_seq_ids=expected_seq_ids,
                expected_cols=len(diff_header),
            )
            diff_schema_path = outdir / f"{config.prefix}.features.diff.schema.tsv"
            _write_schema_manifest(diff_schema_path, diff_header)
            log.info("Wrote and validated streaming features diff table: %s", out_feat_d)
            log.info("Wrote features diff schema: %s", diff_schema_path)

        # Optional global paired side tables are selected from the completed
        # final TSV with a second streaming pass; pandas is not used.
        if bool(getattr(config, "write_side_tables", False)):
            side1_cols = ["seq_id"] + [c for c in final_header if ".input1." in c]
            side2_cols = ["seq_id"] + [c for c in final_header if ".input2." in c]
            if len(side1_cols) > 1:
                out_feat_1 = outdir / f"{config.prefix}.features.input1.tsv"
                stream_select_columns(
                    source_tsv=out_feat,
                    out_tsv=out_feat_1,
                    columns=side1_cols,
                )
                log.info("Wrote streaming features input1 table: %s", out_feat_1)
            if len(side2_cols) > 1:
                out_feat_2 = outdir / f"{config.prefix}.features.input2.tsv"
                stream_select_columns(
                    source_tsv=out_feat,
                    out_tsv=out_feat_2,
                    columns=side2_cols,
                )
                log.info("Wrote streaming features input2 table: %s", out_feat_2)
        else:
            log.info(
                "Skipping global paired side tables. "
                "Use --write-side-tables to enable them."
            )

        # Optional top-level per-feature tables are also generated by streaming
        # column selection from the final TSV.  These are compatibility outputs,
        # not inputs to the merge.
        if bool(getattr(config, "write_per_feature_tables", False)):
            for tag in ["polyrun", "gc", "kmer", "dnashape", "deepbind", "deepsea", "fimo", "fimo_sig"]:
                cols = ["seq_id"] + [c for c in final_header if c.startswith(f"{tag}.")]
                if len(cols) <= 1:
                    continue
                out_path = outdir / f"{config.prefix}_{tag}.tsv"
                stream_select_columns(source_tsv=out_feat, out_tsv=out_path, columns=cols)
                log.info("Wrote streaming top-level %s table: %s", tag, out_path)

                if config.mode == "paired":
                    side1 = ["seq_id"] + [c for c in cols if c.startswith(f"{tag}.input1.")]
                    side2 = ["seq_id"] + [c for c in cols if c.startswith(f"{tag}.input2.")]
                    if len(side1) > 1:
                        stream_select_columns(
                            source_tsv=out_feat,
                            out_tsv=outdir / f"{config.prefix}_{tag}.input1.tsv",
                            columns=side1,
                        )
                    if len(side2) > 1:
                        stream_select_columns(
                            source_tsv=out_feat,
                            out_tsv=outdir / f"{config.prefix}_{tag}.input2.tsv",
                            columns=side2,
                        )
                    tag_diff_cols = ["seq_id"] + [
                        c for c in diff_header if c.startswith(f"{tag}.diff.")
                    ]
                    if out_feat_d is not None and len(tag_diff_cols) > 1:
                        stream_select_columns(
                            source_tsv=out_feat_d,
                            out_tsv=outdir / f"{config.prefix}_{tag}.diff.tsv",
                            columns=tag_diff_cols,
                        )
        else:
            log.info(
                "Skipping top-level per-feature tables. "
                "Use --write-per-feature-tables to enable them."
            )

        # Preserve fimo_summary.tsv compatibility, but build it by streaming
        # from the final table instead of slicing a giant DataFrame.
        if write_fimo_side_tables:
            fimo_cols = ["seq_id"] + [c for c in final_header if c.startswith("fimo.")]
            if len(fimo_cols) > 1:
                rename_map: dict[str, str] = {}
                for db in motif_dbs:
                    db_slug = _slug(db)
                    db_alias = _alias_db(db)
                    for metric in ["n_hits", "min_pvalue", "min_qvalue", "max_score"]:
                        for side in ["input1", "input2"]:
                            canonical = f"fimo.{side}.{db_slug}.{metric}"
                            if canonical in fimo_cols:
                                rename_map[canonical] = f"fimo.{side}.{db_alias}.{metric}"
                        canonical_single = f"fimo.{db_slug}.{metric}"
                        if canonical_single in fimo_cols:
                            rename_map[canonical_single] = f"fimo.{db_alias}.{metric}"
                out_fimo_sum = outdir / f"{config.prefix}.fimo_summary.tsv"
                stream_select_columns(
                    source_tsv=out_feat,
                    out_tsv=out_fimo_sum,
                    columns=fimo_cols,
                    rename=rename_map,
                )
                log.info("Wrote streaming FIMO summary (aliases only): %s", out_fimo_sum)

    _build_features_and_categories(outdir, config.prefix)

    if progress is not None:
        progress.summary(status="DONE")

    return 0
