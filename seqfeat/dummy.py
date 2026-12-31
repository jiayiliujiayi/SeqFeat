"""Deterministic synthetic FASTA inputs for SeqFeat demo runs."""

from dataclasses import replace
from pathlib import Path
import random

from .model_types import Config


def prepare_dummy_inputs(config: Config):
    """Generate dummy FASTA files and return an updated Config."""

    if config.dummy_format.lower() not in {"fasta", "fa", "fna"}:
        raise ValueError(
            "Dummy input generation currently supports FASTA only."
        )

    n = int(config.dummy_n)
    length = int(config.dummy_len)

    if n < 1 or length < 1:
        raise ValueError("Dummy sequence count and length must be positive.")

    paired = config.dummy_paired or config.mode == "paired"

    rng = random.Random(config.dummy_seed)
    alphabet = "ACGT"

    records1 = []
    records2 = []

    for i in range(n):
        seq = "".join(rng.choice(alphabet) for _ in range(length))

        records1.append(f">seq{i + 1}\n{seq}\n")

        if paired:
            pos = length // 2
            alt_base = rng.choice(
                [base for base in alphabet if base != seq[pos]]
            )
            alt = seq[:pos] + alt_base + seq[pos + 1:]

            records2.append(f">seq{i + 1}\n{alt}\n")

    root = Path(config.dummy_outdir).resolve()
    root.mkdir(parents=True, exist_ok=True)

    prefix = Path(config.prefix).name

    if paired:
        input1 = root / f"{prefix}.ref.fa"
        input2 = root / f"{prefix}.alt.fa"
    else:
        input1 = root / f"{prefix}.fa"
        input2 = None

    outputs = [(input1, "".join(records1))]

    if input2 is not None:
        outputs.append((input2, "".join(records2)))

    # Do not overwrite an existing, incompatible input file.
    for path, content in outputs:
        if path.exists() and path.read_text() != content:
            raise FileExistsError(
                f"Incompatible dummy input already exists: {path}. "
                "Use a new prefix or dummy output directory."
            )

    created = []

    try:
        for path, content in outputs:
            if not path.exists():
                with path.open("x") as fh:
                    created.append(path)
                    fh.write(content)

    except Exception:
        for path in created:
            path.unlink(missing_ok=True)
        raise

    updated = replace(
        config,
        input1=input1,
        input2=input2,
        mode="paired" if paired else "single",
    )

    return updated, created
