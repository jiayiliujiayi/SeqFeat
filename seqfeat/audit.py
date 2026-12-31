"""Memory-efficient structural auditing of SeqFeat output directories."""

import csv
import hashlib
import json
import os
import tempfile
from pathlib import Path


def _columns_hash(columns):
    h = hashlib.sha256()
    for column in columns:
        h.update(str(column).encode("utf-8"))
        h.update(b"\0")
    return h.hexdigest()


def _read_schema(path):
    with path.open() as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))

    indices = [int(row["column_index_1based"]) for row in rows]

    if indices != list(range(1, len(rows) + 1)):
        raise ValueError("Invalid schema column indices")

    return [row["column"] for row in rows]


def _validate_table(path, expected_ids, expected_header=None):
    """Validate a TSV without loading its feature matrix into memory."""

    if not path.is_file():
        return "MISSING", 0, 0, [], "Table missing"

    n_rows = 0
    header = []

    try:
        with path.open(encoding="utf-8") as fh:
            header_line = fh.readline()

            if not header_line:
                raise ValueError("Empty table")

            header = header_line.rstrip("\r\n").split("\t")

            if not header or header[0] != "seq_id":
                raise ValueError("Expected seq_id as first column")

            if len(header) != len(set(header)):
                raise ValueError("Duplicate column names")

            if expected_header is not None and header != expected_header:
                raise ValueError("Column schema mismatch")

            n_cols = len(header)

            for n_rows, line in enumerate(fh, start=1):
                line = line.rstrip("\r\n")

                if line.count("\t") + 1 != n_cols:
                    raise ValueError(
                        f"Malformed row {n_rows}: incorrect column count"
                    )

                seq_id = line.partition("\t")[0]

                if n_rows > len(expected_ids):
                    raise ValueError(f"Unexpected extra row {n_rows}")

                if seq_id != expected_ids[n_rows - 1]:
                    raise ValueError(
                        f"Sequence ID mismatch at row {n_rows}: "
                        f"observed={seq_id}; "
                        f"expected={expected_ids[n_rows - 1]}"
                    )

            if n_rows != len(expected_ids):
                raise ValueError(
                    f"Row count mismatch: "
                    f"observed={n_rows}; expected={len(expected_ids)}"
                )

        return "OK", n_rows, len(header), header, "ok"

    except Exception as exc:
        return "FAIL", n_rows, len(header), header, str(exc)


def audit_run(outdir, prefix, output=None):
    """Audit planned chunks and final SeqFeat tables."""

    from .pipeline import _read_seq_ids_from_fasta

    outdir = Path(outdir)
    plan_path = outdir / f"{prefix}.run_plan.json"

    if not plan_path.is_file():
        raise FileNotFoundError(f"Run plan missing: {plan_path}")

    plan = json.loads(plan_path.read_text())

    fasta_path = plan.get("normalized_fasta_1")

    if not fasta_path:
        raise ValueError("Normalized primary FASTA absent from run plan")

    fasta_path = Path(fasta_path)

    if not fasta_path.exists():
        fasta_path = outdir / fasta_path.name

    expected_ids = _read_seq_ids_from_fasta(fasta_path)

    expected_n = int(plan["chunking"]["n_records"])

    if len(expected_ids) != expected_n:
        raise ValueError("Run plan and normalized FASTA row counts disagree")

    if len(expected_ids) != len(set(expected_ids)):
        raise ValueError("Duplicate sequence IDs in normalized FASTA")

    rows = []

    def add(scope, feature, chunk, path, ids, result):
        status, n_rows, n_cols, _, message = result

        rows.append({
            "scope": scope,
            "feature": feature,
            "chunk": chunk,
            "status": status,
            "expected_rows": len(ids),
            "observed_rows": n_rows,
            "observed_columns": n_cols,
            "path": str(path),
            "message": message,
        })

    # Validate final tables against their exported schemas.
    final_names = ["features"]

    if plan.get("mode") == "paired" or plan.get("normalized_fasta_2"):
        final_names.append("features.diff")

    for name in final_names:
        path = outdir / f"{prefix}.{name}.tsv"
        schema_path = outdir / f"{prefix}.{name}.schema.tsv"

        try:
            schema = _read_schema(schema_path)
            result = _validate_table(
                path, expected_ids, expected_header=schema
            )
        except Exception as exc:
            result = ("FAIL", 0, 0, [], str(exc))

        add("final", name, "", path, expected_ids, result)

    # Iterate planned chunks rather than discovered directories.
    feature_chunks = plan["feature_chunks"]

    for feature, chunks in feature_chunks.items():
        next_start = 0

        for chunk in sorted(chunks, key=lambda x: x["row_start"]):
            cid = int(chunk["chunk_id"])
            start = int(chunk["row_start"])
            end = int(chunk["row_end"])

            chunk_name = f"chunk_{cid:04d}"
            task_prefix = f"{prefix}.{feature}.{chunk_name}"

            cdir = (
                outdir / ".out" / "chunks" /
                prefix / feature / chunk_name
            )

            path = cdir / f"{task_prefix}.features.tsv"
            status_path = cdir / f"{task_prefix}.STATUS.json"

            ids = expected_ids[start:end + 1]

            try:
                if start != next_start or end < start or end >= expected_n:
                    raise ValueError("Invalid planned chunk row range")

                if not path.is_file():
                    result = ("MISSING", 0, 0, [], "Chunk table missing")

                else:
                    metadata = json.loads(status_path.read_text())
                    schema = metadata["columns"]

                    if metadata["columns_hash"] != _columns_hash(schema):
                        raise ValueError("Invalid STATUS.json schema hash")

                    if int(metadata["n_cols"]) != len(schema):
                        raise ValueError("STATUS.json column count mismatch")

                    result = _validate_table(
                        path, ids, expected_header=schema
                    )

                    if result[0] == "OK":
                        if int(metadata["n_rows"]) != len(ids):
                            raise ValueError("STATUS.json row count mismatch")

            except Exception as exc:
                result = ("FAIL", 0, 0, [], str(exc))

            add("chunk", feature, chunk_name, path, ids, result)
            next_start = end + 1

        if next_start != expected_n:
            add(
                "plan", feature, "", plan_path, expected_ids,
                ("FAIL", next_start, 0, [],
                 "Incomplete planned chunk coverage"),
            )

    output = Path(output) if output else (
        outdir / "logs" / f"{prefix}.audit.tsv"
    )
    output.parent.mkdir(parents=True, exist_ok=True)

    # Atomic report write.
    fd, tmp = tempfile.mkstemp(dir=output.parent, suffix=".tmp")

    try:
        with os.fdopen(fd, "w", newline="") as fh:
            writer = csv.DictWriter(
                fh,
                fieldnames=list(rows[0]),
                delimiter="\t",
            )
            writer.writeheader()
            writer.writerows(rows)

        os.replace(tmp, output)

    finally:
        Path(tmp).unlink(missing_ok=True)

    return output, all(row["status"] == "OK" for row in rows)
