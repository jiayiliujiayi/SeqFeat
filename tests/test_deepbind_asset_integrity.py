"""Regression tests for DeepBind asset and cache integrity."""

import multiprocessing as mp
import tempfile
import time
import unittest
from pathlib import Path
from unittest.mock import patch

from seqfeat import assets


def _locked_increment(lock_path, counter_path, iterations):
    for _ in range(iterations):
        with assets._deepbind_asset_lock(Path(lock_path)):
            p = Path(counter_path)
            value = int(p.read_text())
            time.sleep(0.002)
            assets._deepbind_atomic_write_text(p, str(value + 1))


class TestDeepBindAssetIntegrity(unittest.TestCase):

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)

        self.root = Path(tmp.name)
        self.bundle = self.root / "bundle"
        self.params = self.bundle / "db" / "params"
        self.params.mkdir(parents=True)

        self.ids_dir = self.bundle / "ids"
        self.ids_dir.mkdir()

        self.ids = (
            self.ids_dir /
            "deepbind.hs.tech_ChIP-seq_SELEX.ids"
        )

        self.models = ["D00001.001", "D00002.001", "D00003.001"]

        for model in self.models:
            (self.params / f"{model}.txt").write_text("test\n")

        db = self.bundle / "db" / "db.tsv"
        db.write_text(
            "ID\tSpecies\tExperiment\n"
            + "".join(
                f"{model}\tHomo sapiens\tChIP-seq\n"
                for model in self.models
            )
        )

        self.original = "\n".join(self.models) + "\n"
        self.ids.write_text(self.original)

    def resolve_ids(self):
        with patch.object(
            assets,
            "_ensure_deepbind_bundle_unlocked",
            return_value=self.bundle,
        ):
            return assets.ensure_deepbind_ids(
                self.root / "assets",
                auto_download=False,
                species="hs",
                tech="ChIP-seq,SELEX",
            )

    def test_valid_cache_preserved(self):
        self.assertEqual(self.resolve_ids(), self.ids)
        self.assertEqual(self.ids.read_text(), self.original)

    def test_missing_parameter_does_not_shrink_cache(self):
        (self.params / f"{self.models[1]}.txt").unlink()

        with self.assertRaisesRegex(
            RuntimeError, "missing/inaccessible parameter"
        ):
            self.resolve_ids()

        self.assertEqual(self.ids.read_text(), self.original)

    def test_empty_cache_rejected_without_rewrite(self):
        self.ids.write_text("")

        with self.assertRaisesRegex(
            RuntimeError, "cache is empty"
        ):
            self.resolve_ids()

        self.assertEqual(self.ids.read_text(), "")

    def test_duplicate_ids_rejected_without_rewrite(self):
        duplicate = self.original + self.models[0] + "\n"
        self.ids.write_text(duplicate)

        with self.assertRaisesRegex(
            RuntimeError, "duplicate IDs"
        ):
            self.resolve_ids()

        self.assertEqual(self.ids.read_text(), duplicate)

    def test_atomic_write_replaces_complete_content(self):
        target = self.root / "atomic.txt"
        target.write_text("old\n")

        content = "new\n" * 1000
        assets._deepbind_atomic_write_text(target, content)

        self.assertEqual(target.read_text(), content)
        self.assertEqual(
            list(self.root.glob(".atomic.txt.*.tmp")), []
        )

    def test_failed_publication_preserves_original(self):
        target = self.root / "atomic.txt"
        target.write_text("original\n")

        with patch.object(
            assets.os,
            "replace",
            side_effect=OSError("injected publication failure"),
        ):
            with self.assertRaises(OSError):
                assets._deepbind_atomic_write_text(
                    target, "replacement\n"
                )

        self.assertEqual(target.read_text(), "original\n")
        self.assertEqual(
            list(self.root.glob(".atomic.txt.*.tmp")), []
        )

    def test_cross_process_lock_serializes_writers(self):
        lock = self.root / "shared.lock"
        counter = self.root / "counter.txt"
        counter.write_text("0")

        ctx = mp.get_context("spawn")
        processes = [
            ctx.Process(
                target=_locked_increment,
                args=(str(lock), str(counter), 10),
            )
            for _ in range(4)
        ]

        try:
            for proc in processes:
                proc.start()

            for proc in processes:
                proc.join(timeout=60)
                self.assertFalse(proc.is_alive())
                self.assertEqual(proc.exitcode, 0)

            self.assertEqual(counter.read_text(), "40")

        finally:
            for proc in processes:
                if proc.is_alive():
                    proc.terminate()
                    proc.join()


if __name__ == "__main__":
    unittest.main()
