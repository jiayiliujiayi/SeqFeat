from __future__ import annotations
from typing import Dict, List
from .fimo import FimoFeature
from .polyrun import PolyRunFeature
from .gc import GCContentFeature
from .kmer import KmerCountsFeature
from .dnashape import DnaShapeFeature
from .deepbind import DeepBindFeature

FEATURE_REGISTRY: Dict[str, object] = {
    "fimo": FimoFeature(),
    "polyrun": PolyRunFeature(),
    "gc": GCContentFeature(),
    "kmer": KmerCountsFeature(),
    "dnashape": DnaShapeFeature(),
    "deepbind": DeepBindFeature(),
}

def resolve_features(requested: List[str]) -> List[object]:
    feats = []
    for f in requested:
        key = f.strip().lower()
        if key not in FEATURE_REGISTRY:
            raise ValueError(f"Unknown feature: {f}. Available: {sorted(FEATURE_REGISTRY)}")
        feats.append(FEATURE_REGISTRY[key])
    return feats
