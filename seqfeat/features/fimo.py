from __future__ import annotations
import shutil
import pandas as pd
from .base import FeatureContext

class FimoFeature:
    name = "fimo"

    def check_deps(self, ctx: FeatureContext) -> None:
        fimo = shutil.which("fimo")
        if ctx.config.strict and not fimo:
            raise RuntimeError("fimo not found in PATH. Install meme-suite or provide a path.")

    def compute(self, ctx: FeatureContext) -> pd.DataFrame:
        # stub for now
        return pd.DataFrame({"seq_id": []})
