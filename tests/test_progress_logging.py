from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from seqfeat.logging_utils import ProgressLogger


class TestProgressLogging(unittest.TestCase):
    def test_human_readable_lines(self):
        with TemporaryDirectory() as tmp:
            log_path = Path(tmp) / "run.progress.log"
            pl = ProgressLogger(log_path, total=2)
            pl.header(prefix="demo", mode="paired", n_records=10, n_chunks=1, executor="local")
            t0 = pl.feature_start("fimo", 1)
            pl.feature_done("fimo", 1, t0, detail="table=demo.fimo.tsv")
            t1 = pl.feature_start("deepsea", 2)
            pl.feature_fail("deepsea", 2, t1, "network timeout")
            pl.summary(status="FAILED")
            text = log_path.read_text()
            for expected in ("SeqFeat progress report", "START    fimo", "FINISHED fimo",
                             "FAILED   deepsea", "Run status          : FAILED",
                             "Completed tasks     : 2/2", "network timeout"):
                self.assertIn(expected, text)

    def test_skip_counts_as_completed(self):
        with TemporaryDirectory() as tmp:
            path = Path(tmp) / "progress.log"
            p = ProgressLogger(path, total=1)
            p.feature_skip("gc", 1, "validated output")
            p.summary()
            self.assertIn("SKIPPED  gc | validated output", path.read_text())
            self.assertIn("Completed tasks     : 1/1", path.read_text())
