from types import SimpleNamespace

import pytest

from seqfeat.resume_guard import (
    fingerprint_fimo_assets,
    fingerprint_deepbind_assets,
)


def config(root):
    return SimpleNamespace(outdir=root, prefix="demo")


def make_deepbind_assets(root):
    bundle = root / "deepbind"
    params = bundle / "db" / "params"
    params.mkdir(parents=True)

    exe = bundle / "deepbind"
    ids = bundle / "models.ids"

    exe.write_bytes(b"exe-A")
    ids.write_text("D00001.001\nD00002.001\n")

    (params / "D00001.001.txt").write_bytes(b"param-A")
    (params / "D00002.001.txt").write_bytes(b"param-B")

    return {
        "root": str(bundle),
        "exe": str(exe),
        "ids_file": str(ids),
        "model_ids": ["D00001.001", "D00002.001"],
    }


def test_fimo_asset_content_change(tmp_path):
    cfg = config(tmp_path)
    motif = tmp_path / "motifs.meme"

    motif.write_bytes(b"database-A")

    first = fingerprint_fimo_assets(cfg, ["CIS_BP"], [motif])
    second = fingerprint_fimo_assets(cfg, ["CIS_BP"], [motif])

    assert first == second

    motif.write_bytes(b"database-B")

    with pytest.raises(RuntimeError, match="Incompatible cached fimo"):
        fingerprint_fimo_assets(cfg, ["CIS_BP"], [motif])


@pytest.mark.parametrize("component", [
    "executable",
    "ids",
    "parameters",
    "model_order",
])
def test_deepbind_asset_content_change(tmp_path, component):
    cfg = config(tmp_path)
    descriptor = make_deepbind_assets(tmp_path)

    first = fingerprint_deepbind_assets(cfg, descriptor)
    assert fingerprint_deepbind_assets(cfg, descriptor) == first

    root = tmp_path / "deepbind"

    if component == "executable":
        (root / "deepbind").write_bytes(b"exe-B")

    elif component == "ids":
        (root / "models.ids").write_text(
            "D00003.001\nD00002.001\n"
        )

    elif component == "parameters":
        (root / "db/params/D00001.001.txt").write_bytes(
            b"param-C"
        )

    elif component == "model_order":
        descriptor["model_ids"].reverse()

    with pytest.raises(
        RuntimeError, match="Incompatible cached deepbind"
    ):
        fingerprint_deepbind_assets(cfg, descriptor)


def test_unselected_asset_change_is_compatible(tmp_path):
    cfg = config(tmp_path)
    descriptor = make_deepbind_assets(tmp_path)

    first = fingerprint_deepbind_assets(cfg, descriptor)

    unrelated = (
        tmp_path / "deepbind/db/params/D99999.001.txt"
    )
    unrelated.write_bytes(b"unselected-model")

    assert fingerprint_deepbind_assets(cfg, descriptor) == first


def test_missing_asset_manifest_with_existing_chunks(tmp_path):
    cfg = config(tmp_path)
    motif = tmp_path / "motifs.meme"
    motif.write_bytes(b"database-A")

    chunk = tmp_path / ".out/chunks/demo/fimo/chunk_0000"
    chunk.mkdir(parents=True)

    (chunk / "demo.fimo.chunk_0000.features.tsv").write_text(
        "seq_id\tfimo.score\nseq0\t1\n"
    )

    with pytest.raises(
        RuntimeError,
        match="lack an asset compatibility record",
    ):
        fingerprint_fimo_assets(cfg, ["CIS_BP"], [motif])


def test_reference_genome_content_change(tmp_path):
    from seqfeat.resume_guard import fingerprint_reference_genome

    cfg = config(tmp_path)
    cfg.genome = "hg38"

    reference = tmp_path / "hg38.fa"

    reference.write_text(">chr1\nAAAA\n")

    first = fingerprint_reference_genome(cfg, reference)

    assert fingerprint_reference_genome(cfg, reference) == first

    manifest = (
        tmp_path / ".out/cache_compatibility/"
        "demo.assets.reference_genome.json"
    )

    original = manifest.read_bytes()

    # Same filename, chromosome identifier, and sequence length.
    reference.write_text(">chr1\nCCCC\n")

    with pytest.raises(
        RuntimeError,
        match="Incompatible cached reference_genome",
    ):
        fingerprint_reference_genome(cfg, reference)

    assert manifest.read_bytes() == original


def test_missing_reference_manifest_with_existing_chunks(tmp_path):
    from seqfeat.resume_guard import fingerprint_reference_genome

    cfg = config(tmp_path)
    cfg.genome = "hg38"

    reference = tmp_path / "hg38.fa"
    reference.write_text(">chr1\nAAAA\n")

    chunk = tmp_path / ".out/chunks/demo/gc/chunk_0000"
    chunk.mkdir(parents=True)

    (chunk / "demo.gc.chunk_0000.features.tsv").write_text(
        "seq_id\tgc.gc_content\nseq0\t0\n"
    )

    with pytest.raises(
        RuntimeError,
        match="lack an asset compatibility record",
    ):
        fingerprint_reference_genome(cfg, reference)


@pytest.mark.parametrize("component", [
    "model_py",
    "weights",
    "targets",
])
def test_sei_asset_content_change(tmp_path, component):
    from seqfeat.resume_guard import fingerprint_sei_assets

    cfg = config(tmp_path)

    assets = SimpleNamespace(
        model_py=tmp_path / "sei.py",
        weights=tmp_path / "sei.pth",
        targets=tmp_path / "target.names",
    )

    assets.model_py.write_bytes(b"model-A")
    assets.weights.write_bytes(b"weights-A")
    assets.targets.write_bytes(b"target-A")

    first = fingerprint_sei_assets(cfg, assets)

    assert fingerprint_sei_assets(cfg, assets) == first

    manifest = (
        tmp_path / ".out/cache_compatibility/"
        "demo.assets.deepsea.json"
    )

    original = manifest.read_bytes()

    getattr(assets, component).write_bytes(b"modified")

    with pytest.raises(
        RuntimeError,
        match="Incompatible cached deepsea",
    ):
        fingerprint_sei_assets(cfg, assets)

    assert manifest.read_bytes() == original


def test_unused_sei_resource_change_is_compatible(tmp_path):
    from seqfeat.resume_guard import fingerprint_sei_assets

    cfg = config(tmp_path)

    assets = SimpleNamespace(
        model_py=tmp_path / "sei.py",
        weights=tmp_path / "sei.pth",
        targets=tmp_path / "target.names",
    )

    assets.model_py.write_bytes(b"model-A")
    assets.weights.write_bytes(b"weights-A")
    assets.targets.write_bytes(b"target-A")

    first = fingerprint_sei_assets(cfg, assets)

    unused = tmp_path / "unused_resource.txt"
    unused.write_bytes(b"unrelated-resource")

    assert fingerprint_sei_assets(cfg, assets) == first
