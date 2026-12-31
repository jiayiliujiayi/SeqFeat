from __future__ import annotations

import csv
import math
import os
from collections import defaultdict
from pathlib import Path
from typing import Callable, Iterable, Optional, Sequence


_MISSING_ALT_TOKENS = {"", "nan", "none", "na", "<na>"}


def _valid_float(value: object) -> Optional[float]:
    try:
        x = float(str(value).strip())
    except (TypeError, ValueError):
        return None
    return x if math.isfinite(x) else None


def _atomic_replace(tmp_path: Path, final_path: Path) -> None:
    final_path.parent.mkdir(parents=True, exist_ok=True)
    os.replace(tmp_path, final_path)


def summarize_fimo_sig_hits_sparse(
    *,
    raw_fimo_db_tsv: Optional[Path],
    out_sig_tsv: Path,
    db_alias: str,
    q_cutoff: float,
    expected_motifs: Sequence[tuple[str, str]],
    seq_ids: Sequence[str],
    safe_col_token: Callable[[object], str],
) -> None:
    """Write a fixed-schema FIMO significant-hit table with bounded memory.

    The raw input is consumed row-by-row.  Only significant observations are
    retained, as sparse per-(sequence,motif) ``[count, score_sum]`` aggregates.
    The dense fixed schema is materialized only one output row at a time.

    This is intentionally chunk-local: ``seq_ids`` should be the sequence IDs
    for one FIMO execution chunk, in authoritative FASTA order.  Summarizing
    chunks independently is mathematically equivalent to a run-level groupby
    because n_hits and mean_score depend only on one sequence/motif pair.
    """
    if raw_fimo_db_tsv is None:
        raise ValueError("FIMO raw input path must not be None")

    raw_fimo_db_tsv = Path(raw_fimo_db_tsv)

    if not raw_fimo_db_tsv.is_file():
        raise FileNotFoundError(
            f"Missing FIMO raw input: {raw_fimo_db_tsv}"
        )

    if raw_fimo_db_tsv.stat().st_size == 0:
        raise RuntimeError(
            f"Empty FIMO raw input without header: {raw_fimo_db_tsv}"
        )

    out_sig_tsv = Path(out_sig_tsv)
    out_sig_tsv.parent.mkdir(parents=True, exist_ok=True)

    motif_alt_map = {
        str(motif_id): str(motif_alt_id)
        for motif_id, motif_alt_id in expected_motifs
    }

    # Use the exact legacy column naming and deterministic ordering.
    token_to_cols: dict[str, tuple[str, str]] = {}
    for motif_id, motif_alt_id in expected_motifs:
        token = (
            f"{db_alias}_"
            f"motif_id_{safe_col_token(motif_id)}_"
            f"alt_id_{safe_col_token(motif_alt_id)}"
        )
        token_to_cols[token] = (f"fimo_n_{token}", f"fimo_score_{token}")

    n_columns = sorted(v[0] for v in token_to_cols.values())
    score_columns = sorted(v[1] for v in token_to_cols.values())
    header = ["seq_id"] + n_columns + score_columns

    # Map emitted column names back to motif tokens once, avoiding repeated
    # string parsing while writing every sequence row.
    n_col_to_token = {n: token for token, (n, _s) in token_to_cols.items()}
    s_col_to_token = {s: token for token, (_n, s) in token_to_cols.items()}
    n_tokens = [n_col_to_token[c] for c in n_columns]
    s_tokens = [s_col_to_token[c] for c in score_columns]

    # seq_id -> motif token -> [count, score_sum]
    hits: dict[str, dict[str, list[float]]] = defaultdict(dict)

    with raw_fimo_db_tsv.open("r", encoding="utf-8", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        if reader.fieldnames is None:
            raise RuntimeError(f"FIMO TSV has no header: {raw_fimo_db_tsv}")

        needed = {"motif_id", "motif_alt_id", "sequence_name", "score", "q-value"}
        missing = needed - set(reader.fieldnames)
        if missing:
            raise RuntimeError(
                f"Missing columns in {raw_fimo_db_tsv}: {sorted(missing)}"
            )

        for row in reader:
            q_value = _valid_float(row.get("q-value"))
            if q_value is None or q_value > q_cutoff:
                continue
            score = _valid_float(row.get("score"))
            if score is None:
                continue

            seq_id = str(row.get("sequence_name", ""))
            motif_id = str(row.get("motif_id", ""))
            motif_alt_id = str(row.get("motif_alt_id", "")).strip()
            if motif_alt_id.lower() in _MISSING_ALT_TOKENS:
                motif_alt_id = motif_alt_map.get(motif_id, motif_id)

            token = (
                f"{db_alias}_"
                f"motif_id_{safe_col_token(motif_id)}_"
                f"alt_id_{safe_col_token(motif_alt_id)}"
            )

            # Preserve the fixed motif-DB schema. Hits outside that schema
            # were not represented by the legacy expected-column fill path.
            if token not in token_to_cols:
                continue

            seq_hits = hits[seq_id]
            state = seq_hits.get(token)
            if state is None:
                seq_hits[token] = [1.0, score]
            else:
                state[0] += 1.0
                state[1] += score

    tmp = out_sig_tsv.with_name(out_sig_tsv.name + ".tmp")
    tmp.unlink(missing_ok=True)
    try:
        with tmp.open("w", encoding="utf-8", newline="") as out_fh:
            writer = csv.writer(out_fh, delimiter="\t", lineterminator="\n")
            writer.writerow(header)

            for seq_id in map(str, seq_ids):
                seq_hits = hits.get(seq_id, {})

                n_values: list[str] = []
                for token in n_tokens:
                    state = seq_hits.get(token)
                    n_values.append(str(int(state[0])) if state is not None else "0")

                score_values: list[str] = []
                for token in s_tokens:
                    state = seq_hits.get(token)
                    if state is None or state[0] == 0:
                        score_values.append("0")
                    else:
                        score_values.append(format(state[1] / state[0], ".15g"))

                writer.writerow([seq_id] + n_values + score_values)

        _atomic_replace(tmp, out_sig_tsv)
    except Exception:
        tmp.unlink(missing_ok=True)
        raise
