from __future__ import annotations

from dataclasses import dataclass
from typing import Protocol, Optional, Dict, Any

import pandas as pd
from ..model_types import Config

@dataclass
class FeatureContext:
    """Shared context provided by pipeline to features."""
    config: Config
    fasta1: Optional[str] = None
    fasta2: Optional[str] = None
    extra: Dict[str, Any] | None = None

class Feature(Protocol):
    name: str
    def check_deps(self, ctx: FeatureContext) -> None: ...
    def compute(self, ctx: FeatureContext) -> pd.DataFrame: ...
