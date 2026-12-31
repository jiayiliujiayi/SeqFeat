from __future__ import annotations

import logging
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

from seqfeat.logging_utils import init_logging, ProgressLogger


class TestLoggingUtils(unittest.TestCase):
    def setUp(self):
        self.tmp = TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.out = Path(self.tmp.name) / "out"
        self.root = logging.getLogger()
        self.old_handlers = self.root.handlers[:]
        self.old_level = self.root.level
        # init_logging owns its handlers, so detach pytest/other host handlers.
        for handler in self.old_handlers:
            self.root.removeHandler(handler)
        self.addCleanup(self.restore_logging)

    def restore_logging(self):
        for handler in self.root.handlers[:]:
            self.root.removeHandler(handler)
            handler.close()
        for handler in self.old_handlers:
            self.root.addHandler(handler)
        self.root.setLevel(self.old_level)

    def test_default_progress_and_verbose_paths(self):
        progress, verbose = init_logging(self.out, "demo")
        self.assertEqual(progress, self.out / "progress_logs/demo.progress.log")
        self.assertEqual(verbose, self.out / "logs/demo.seqfeat.log")
        self.assertTrue(progress.parent.is_dir())
        self.assertTrue(verbose.is_file())

    def test_explicit_progress_file(self):
        explicit = self.out / "custom/run.log"
        progress, verbose = init_logging(self.out, "demo", log_file=explicit)
        self.assertEqual(progress, explicit)
        self.assertTrue(explicit.parent.is_dir())
        self.assertEqual(verbose, self.out / "logs/demo.seqfeat.log")

    def test_explicit_progress_directory(self):
        folder = self.out / "reports"
        progress, _ = init_logging(self.out, "demo", log_file=folder)
        self.assertEqual(progress, folder / "demo.progress.log")

    def test_verbose_and_progress_are_separate(self):
        progress, verbose = init_logging(self.out, "demo", log_level="WARNING")
        logger = logging.getLogger("seqfeat.pipeline")
        logger.debug("debug record")
        logger.info("Submitted chunk")
        logger.warning("Feature failed")
        ProgressLogger(progress, total=1).note("Run milestone")
        for handler in self.root.handlers:
            handler.flush()
        detailed = verbose.read_text()
        self.assertIn("debug record", detailed)
        self.assertIn("Submitted chunk", detailed)
        self.assertIn("Feature failed", detailed)
        self.assertEqual(progress.read_text(), "Run milestone\n")
        console = next(h for h in self.root.handlers if not isinstance(h, logging.FileHandler))
        self.assertEqual(console.level, logging.WARNING)
