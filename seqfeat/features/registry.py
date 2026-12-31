from __future__ import annotations

from typing import Iterable, List

from .deepbind import DeepBindFeature
from .deepsea import DeepSeaFeature
from .dnashape import DnaShapeFeature
from .fimo import FimoFeature
from .gc import GCContentFeature
from .kmer import KmerCountsFeature
from .polyrun import PolyRunFeature

FEATURE_REGISTRY = {
    "polyrun": PolyRunFeature,
    "gc": GCContentFeature,
    "kmer": KmerCountsFeature,
    "fimo": FimoFeature,
    "dnashape": DnaShapeFeature,
    "deepbind": DeepBindFeature,
    "deepsea": DeepSeaFeature,
}

ALL_FEATURES = list(FEATURE_REGISTRY.keys())


def resolve_feature_names(features: str | Iterable[str]) -> List[str]:
    if features is None:
        raise ValueError("No features provided")

    if isinstance(features, str):
        toks = [x.strip().lower() for x in features.split(",") if x.strip()]
    else:
        toks = []
        for x in features:
            for y in str(x).split(","):
                y = y.strip().lower()
                if y:
                    toks.append(y)

    expanded: list[str] = []
    for t in toks:
        if t == "all":
            expanded.extend(ALL_FEATURES)
        else:
            expanded.append(t)

    seen = set()
    ordered: list[str] = []
    for t in expanded:
        if t not in seen:
            seen.add(t)
            ordered.append(t)

    for t in ordered:
        if t not in FEATURE_REGISTRY:
            raise ValueError(f"Unknown feature: {t}. Available: {sorted(FEATURE_REGISTRY.keys())}")
    return ordered


def resolve_features(features: str | Iterable[str]) -> List[object]:
    return [FEATURE_REGISTRY[t]() for t in resolve_feature_names(features)]
