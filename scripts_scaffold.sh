set -euo pipefail

# 1) Directories
mkdir -p scripts
mkdir -p seqfeat/features
mkdir -p tests/data

# 2) .gitignore (append if exists)
touch .gitignore
grep -q "^\# SeqFeat ignores" .gitignore 2>/dev/null || cat >> .gitignore << "GITIGNORE"

# SeqFeat ignores
out/
build/
dist/
*.egg-info/
__pycache__/
*.pyc
.pytest_cache/
.mypy_cache/
.ruff_cache/
.DS_Store

# Assets are large; keep directory but avoid committing large FASTAs
assets/genome/*.fa
assets/genome/*.fa.gz
assets/genome/*.fai
assets/genome/*.sizes
GITIGNORE

# 3) Feature plugin scaffold
cat > seqfeat/features/__init__.py << "PY"
\"\"\"Feature implementations live here.\"\"\"
PY

cat > seqfeat/features/base.py << "PY"
from __future__ import annotations

from dataclasses import dataclass
from typing import Protocol, Optional, Dict, Any

import pandas as pd

from ..types import Config

@dataclass
class FeatureContext:
    \"\"\"Shared context provided by pipeline to features.\"\"\"
    config: Config
    # normalized/sanitized fasta paths (where applicable)
    fasta1: Optional[str] = None
    fasta2: Optional[str] = None
    # could include asset paths, temp dirs, etc.
    extra: Dict[str, Any] | None = None


class Feature(Protocol):
    \"\"\"Interface for a feature module.\"\"\"
    name: str

    def check_deps(self, ctx: FeatureContext) -> None:
        ...

    def compute(self, ctx: FeatureContext) -> pd.DataFrame:
        \"\"\"Return a DF keyed by seq_id.\"\"\"
        ...
PY

cat > seqfeat/features/registry.py << "PY"
from __future__ import annotations

from typing import Dict, List

from .fimo import FimoFeature
# later: from .dnashape import DNAshapeFeature, etc.

FEATURE_REGISTRY: Dict[str, object] = {
    "fimo": FimoFeature(),
    # "dna_shape": DNAshapeFeature(),
    # "deepsea": DeepSEAFeature(),
}

def resolve_features(requested: List[str]) -> List[object]:
    feats = []
    for f in requested:
        key = f.strip().lower()
        if key not in FEATURE_REGISTRY:
            raise ValueError(f"Unknown feature: {f}. Available: {sorted(FEATURE_REGISTRY)}")
        feats.append(FEATURE_REGISTRY[key])
    return feats
PY

cat > seqfeat/features/fimo.py << "PY"
from __future__ import annotations

import shutil
import pandas as pd

from .base import FeatureContext

class FimoFeature:
    name = "fimo"

    def check_deps(self, ctx: FeatureContext) -> None:
        # placeholder: later check MEME/FIMO binary, motif files, etc.
        fimo = shutil.which("fimo")
        if ctx.config.strict and not fimo:
            raise RuntimeError("fimo not found in PATH. Install meme-suite (or provide a path).")

    def compute(self, ctx: FeatureContext) -> pd.DataFrame:
        # stub: returns empty DF with seq_id index
        # pipeline will merge by seq_id; for now we return an empty table.
        return pd.DataFrame({"seq_id": []})
PY

# 4) Move test fixtures into tests/data if present (non-destructive)
for f in tests/locs.bed tests/locs.fasta tests/vars.tsv; do
  if [ -f "$f" ]; then
    mv -n "$f" tests/data/
  fi
done

# If you have locs.vcf (old), keep it but it is not a true VCF in this project.
# move it too if you want:
if [ -f tests/locs.vcf ]; then
  mv -n tests/locs.vcf tests/data/
fi

# 5) Minimal pytest files (do not assume too much; smoke coverage)
cat > tests/test_cli_smoke.py << "PY"
import subprocess
from pathlib import Path

def test_cli_help():
    r = subprocess.run(["seqfeat", "--help"], capture_output=True, text=True)
    assert r.returncode == 0
    assert "Commands" in r.stdout or "Usage" in r.stdout

def test_cli_dryrun_fasta(tmp_path: Path):
    data = Path("tests/data/locs.fasta")
    if not data.exists():
        return
    outdir = tmp_path / "out"
    r = subprocess.run(
        ["seqfeat", "run",
         "--dryrun",
         "--features", "fimo",
         "--input1", str(data),
         "--outdir", str(outdir),
         "--prefix", "smoke_fa"],
        capture_output=True, text=True
    )
    assert r.returncode == 0
    assert (outdir / "smoke_fa.run_plan.json").exists()
PY

cat > tests/test_input_reader.py << "PY"
from pathlib import Path
from seqfeat.input_reader import detect_format

def test_detect_format():
    assert detect_format(Path("x.fa")) in ("fasta",)
    assert detect_format(Path("x.fasta")) in ("fasta",)
    assert detect_format(Path("x.bed")) in ("bed",)
    assert detect_format(Path("x.tsv")) in ("vcf_tsv",)
PY

cat > tests/test_sanitize.py << "PY"
import pandas as pd
from seqfeat.sanitize import sanitize_vcf_tsv

def test_sanitize_vcf_tsv_assigns_seq_ids(tmp_path):
    df = pd.DataFrame({
        "chr": ["chr1","chr1"],
        "pos": [100, 101],
        "name": ["weird:*<>", "."],
        "ref": ["A","C"],
        "alt": ["G","T"],
    })
    df_s, mapping, had_id = sanitize_vcf_tsv(df, tmp_path, "t", sanitize=True)
    assert "name" in df_s.columns
    assert df_s["name"].tolist() == ["seq0","seq1"]
    assert mapping is not None
    assert mapping["seq_id"].tolist() == ["seq0","seq1"]
PY

cat > tests/test_normalize.py << "PY"
import pandas as pd
from pathlib import Path

from seqfeat.normalize import vcf_tsv_to_bed

def test_vcf_tsv_to_bed_window_len():
    df = pd.DataFrame({
        "chr": ["chr1"],
        "pos": [1000],
        "name": ["seq0"],
        "ref": ["A"],
        "alt": ["G"],
    })
    flank = 150
    out = vcf_tsv_to_bed(df, flank=flank)
    assert int(out.loc[0, "end"] - out.loc[0, "start"]) == 2*flank + 1
PY

# 6) Developer scripts
cat > scripts/dev_smoke.sh << "SH"
#!/usr/bin/env bash
set -euo pipefail

OUTDIR="${1:-out}"
ASSETDIR="${2:-assets}"

echo "[1/3] Help"
seqfeat --help >/dev/null
seqfeat run --help >/dev/null

echo "[2/3] Dryrun FASTA"
if [ -f tests/data/locs.fasta ]; then
  seqfeat run --dryrun --features fimo --input1 tests/data/locs.fasta --outdir "$OUTDIR" --prefix smoke_fa
  ls -lh "$OUTDIR/smoke_fa.run_plan.json"
fi

echo "[3/3] Dryrun VCF TSV"
if [ -f tests/data/vars.tsv ]; then
  seqfeat run --dryrun --features fimo --input1 tests/data/vars.tsv --genome hg19 --asset-dir "$ASSETDIR" --flank 150 --outdir "$OUTDIR" --prefix smoke_vcf
  ls -lh "$OUTDIR/smoke_vcf.run_plan.json"
fi

echo "OK"
SH
chmod +x scripts/dev_smoke.sh

cat > scripts/clean.sh << "SH"
#!/usr/bin/env bash
set -euo pipefail
rm -rf build dist *.egg-info .pytest_cache .ruff_cache .mypy_cache __pycache__
echo "Cleaned build caches."
SH
chmod +x scripts/clean.sh

cat > scripts/lint.sh << "SH"
#!/usr/bin/env bash
set -euo pipefail
python -m compileall seqfeat
echo "Syntax OK (compileall)."
SH
chmod +x scripts/lint.sh

echo "Scaffold complete."
echo "Next: run pytest
