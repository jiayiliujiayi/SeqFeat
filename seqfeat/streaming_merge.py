from __future__ import annotations

import csv
import math
import os
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Dict, Iterator, Mapping, Optional, Sequence


@dataclass(frozen=True)
class StreamingTsvSource:
    """A logical feature table backed by one or more ordered chunk TSVs."""

    name: str
    paths: tuple[Path, ...]
    input_header: tuple[str, ...]
    output_columns: tuple[str, ...]


def read_tsv_header(path: Path) -> list[str]:
    path = Path(path)
    with path.open("r", encoding="utf-8", newline="") as fh:
        reader = csv.reader(fh, delimiter="\t")
        try:
            return next(reader)
        except StopIteration as exc:
            raise RuntimeError(f"Empty TSV: {path}") from exc


def build_streaming_source(
    *,
    name: str,
    paths: Sequence[Path],
    rename: Optional[Mapping[str, str]] = None,
) -> StreamingTsvSource:
    paths = tuple(Path(p) for p in paths)
    if not paths:
        raise RuntimeError(f"No TSV paths supplied for streaming source '{name}'")

    header = read_tsv_header(paths[0])
    if not header or header[0] != "seq_id":
        raise RuntimeError(
            f"Streaming source '{name}' must have seq_id as its first column: {paths[0]}"
        )

    for path in paths[1:]:
        other = read_tsv_header(path)
        if other != header:
            raise RuntimeError(
                f"Chunk schemas differ for feature '{name}': {paths[0]} vs {path}"
            )

    rename = dict(rename or {})
    output_columns = tuple(rename.get(c, c) for c in header if c != "seq_id")
    if len(output_columns) != len(set(output_columns)):
        raise RuntimeError(f"Duplicate output columns within streaming source '{name}'")

    return StreamingTsvSource(
        name=name,
        paths=paths,
        input_header=tuple(header),
        output_columns=output_columns,
    )


def _iter_source_rows(source: StreamingTsvSource) -> Iterator[tuple[str, list[str]]]:
    expected_header = list(source.input_header)
    for path in source.paths:
        with path.open("r", encoding="utf-8", newline="") as fh:
            reader = csv.reader(fh, delimiter="\t")
            try:
                header = next(reader)
            except StopIteration as exc:
                raise RuntimeError(f"Empty TSV: {path}") from exc
            if header != expected_header:
                raise RuntimeError(
                    f"TSV schema changed during streaming merge: {path}"
                )
            for row_no, row in enumerate(reader, start=2):
                if len(row) != len(expected_header):
                    raise RuntimeError(
                        f"Malformed TSV row: path={path} row={row_no} "
                        f"expected_fields={len(expected_header)} observed_fields={len(row)}"
                    )
                yield str(row[0]), row[1:]


def _fill_value(value: str) -> str:
    s = "" if value is None else str(value).strip()
    if s == "" or s.lower() in {"nan", "na", "none", "null"}:
        return "0"
    return s


def _numeric(value: str) -> float:
    s = "" if value is None else str(value).strip()
    if s == "" or s.lower() in {"nan", "na", "none", "null"}:
        return 0.0
    try:
        x = float(s)
    except ValueError:
        return 0.0
    return x if math.isfinite(x) else 0.0


def _format_numeric(value: float) -> str:
    if not math.isfinite(value) or value == 0.0:
        return "0"
    return f"{value:.8g}"


def _diff_pairs(columns: Sequence[str], *, strict: bool) -> list[tuple[int, int, str]]:
    columns = list(columns)
    index = {c: i for i, c in enumerate(columns)}
    pairs: list[tuple[int, int, str]] = []
    missing: list[str] = []

    for c1 in columns:
        if ".input1." not in c1:
            continue
        c2 = c1.replace(".input1.", ".input2.", 1)
        if c2 not in index:
            missing.append(c2)
            continue
        pairs.append((index[c1], index[c2], c1.replace(".input1.", ".diff.", 1)))

    if missing and strict:
        raise RuntimeError(
            "Asymmetric paired feature schema during streaming diff merge: "
            f"missing_input2_columns={len(missing)} examples={missing[:10]}"
        )

    pairs.sort(key=lambda x: x[2])
    return pairs


def _atomic_replace(tmp_path: Path, final_path: Path) -> None:
    final_path.parent.mkdir(parents=True, exist_ok=True)
    os.replace(tmp_path, final_path)


def stream_merge_feature_tables(
    *,
    backbone_seq_ids: Sequence[str],
    sources: Sequence[StreamingTsvSource],
    out_features: Path,
    out_diff: Optional[Path] = None,
    strict: bool = False,
    zero_columns: Optional[Sequence[str]] = None,
) -> tuple[list[str], list[str], list[Dict[str, Any]]]:
    """Horizontally merge feature TSVs by verified row order with O(width) memory.

    Each source may span a different number/size of chunks.  Its chunk files are
    treated as one continuous ordered row stream.  For every output row, each
    source seq_id must exactly equal the FASTA-backbone seq_id.
    """

    backbone = [str(x) for x in backbone_seq_ids]
    sources = list(sources)
    if not backbone:
        raise RuntimeError("Streaming final merge requires a non-empty seq_id backbone")
    if not sources:
        raise RuntimeError("Streaming final merge received no feature sources")

    seen: dict[str, str] = {}
    all_columns: list[str] = []
    for source in sources:
        for c in source.output_columns:
            if c in seen:
                raise RuntimeError(
                    f"Duplicate feature column '{c}' from sources '{seen[c]}' and '{source.name}'"
                )
            seen[c] = source.name
            all_columns.append(c)

    for c in zero_columns or ():
        if c not in seen:
            seen[c] = "<fixed-schema-zero-fill>"
            all_columns.append(c)

    all_columns = sorted(all_columns)
    final_header = ["seq_id"] + all_columns
    col_index = {c: i for i, c in enumerate(all_columns)}
    destinations = [[col_index[c] for c in source.output_columns] for source in sources]

    pairs = _diff_pairs(all_columns, strict=strict) if out_diff is not None else []
    diff_header = ["seq_id"] + [name for _, _, name in pairs]

    out_features = Path(out_features)
    out_features.parent.mkdir(parents=True, exist_ok=True)
    feat_tmp = out_features.with_name(out_features.name + ".tmp")
    feat_tmp.unlink(missing_ok=True)

    diff_tmp: Optional[Path] = None
    if out_diff is not None and pairs:
        out_diff = Path(out_diff)
        out_diff.parent.mkdir(parents=True, exist_ok=True)
        diff_tmp = out_diff.with_name(out_diff.name + ".tmp")
        diff_tmp.unlink(missing_ok=True)

    iters = [iter(_iter_source_rows(source)) for source in sources]
    observed = [0 for _ in sources]

    try:
        with feat_tmp.open("w", encoding="utf-8", newline="") as feat_fh:
            feat_writer = csv.writer(feat_fh, delimiter="\t", lineterminator="\n")
            feat_writer.writerow(final_header)

            diff_fh = None
            diff_writer = None
            try:
                if diff_tmp is not None:
                    diff_fh = diff_tmp.open("w", encoding="utf-8", newline="")
                    diff_writer = csv.writer(diff_fh, delimiter="\t", lineterminator="\n")
                    diff_writer.writerow(diff_header)

                for row_i, expected_seq_id in enumerate(backbone):
                    values = ["0"] * len(all_columns)

                    for source_i, (source, iterator, dests) in enumerate(
                        zip(sources, iters, destinations)
                    ):
                        try:
                            observed_seq_id, source_values = next(iterator)
                        except StopIteration as exc:
                            raise RuntimeError(
                                f"Streaming source ended early: feature={source.name} "
                                f"row={row_i} expected_seq_id={expected_seq_id}"
                            ) from exc

                        observed[source_i] += 1
                        if observed_seq_id != expected_seq_id:
                            raise RuntimeError(
                                "Sequence-order mismatch during streaming final merge: "
                                f"feature={source.name} row={row_i} "
                                f"expected_seq_id={expected_seq_id} observed_seq_id={observed_seq_id}"
                            )
                        if len(source_values) != len(dests):
                            raise RuntimeError(
                                f"Streaming schema mismatch for feature={source.name}: "
                                f"values={len(source_values)} destinations={len(dests)}"
                            )
                        for dest, value in zip(dests, source_values):
                            values[dest] = _fill_value(value)

                    feat_writer.writerow([expected_seq_id] + values)

                    if diff_writer is not None:
                        dvals = [
                            _format_numeric(_numeric(values[right]) - _numeric(values[left]))
                            for left, right, _ in pairs
                        ]
                        diff_writer.writerow([expected_seq_id] + dvals)

                for source, iterator in zip(sources, iters):
                    try:
                        extra_seq_id, _ = next(iterator)
                    except StopIteration:
                        continue
                    raise RuntimeError(
                        f"Streaming source contains extra rows: feature={source.name} "
                        f"first_extra_seq_id={extra_seq_id}"
                    )
            finally:
                if diff_fh is not None:
                    diff_fh.close()
    except Exception:
        feat_tmp.unlink(missing_ok=True)
        if diff_tmp is not None:
            diff_tmp.unlink(missing_ok=True)
        raise

    _atomic_replace(feat_tmp, out_features)
    if diff_tmp is not None and out_diff is not None:
        _atomic_replace(diff_tmp, out_diff)

    report: list[Dict[str, Any]] = []
    for source, n_obs in zip(sources, observed):
        report.append({
            "feature": source.name,
            "status": "OK",
            "expected_rows": len(backbone),
            "observed_rows": n_obs,
            "observed_columns": len(source.input_header),
            "missing_vs_backbone": 0,
            "extra_vs_backbone": 0,
            "duplicated_seq_ids": 0,
            "join_type": "verified_ordered_stream",
            "path": ",".join(str(p) for p in source.paths),
            "message": "",
        })

    return final_header, diff_header, report


def stream_select_columns(
    *,
    source_tsv: Path,
    out_tsv: Path,
    columns: Sequence[str],
    rename: Optional[Mapping[str, str]] = None,
) -> None:
    """Stream a column subset from a TSV without pandas."""
    source_tsv = Path(source_tsv)
    out_tsv = Path(out_tsv)
    rename = dict(rename or {})
    header = read_tsv_header(source_tsv)
    index = {c: i for i, c in enumerate(header)}
    missing = [c for c in columns if c not in index]
    if missing:
        raise RuntimeError(f"Columns missing from {source_tsv}: {missing[:10]}")
    idx = [index[c] for c in columns]

    out_tsv.parent.mkdir(parents=True, exist_ok=True)
    tmp = out_tsv.with_name(out_tsv.name + ".tmp")
    tmp.unlink(missing_ok=True)
    try:
        with source_tsv.open("r", encoding="utf-8", newline="") as src, tmp.open(
            "w", encoding="utf-8", newline=""
        ) as dst:
            reader = csv.reader(src, delimiter="\t")
            writer = csv.writer(dst, delimiter="\t", lineterminator="\n")
            next(reader)
            writer.writerow([rename.get(c, c) for c in columns])
            for row in reader:
                writer.writerow([row[i] for i in idx])
    except Exception:
        tmp.unlink(missing_ok=True)
        raise
    _atomic_replace(tmp, out_tsv)
