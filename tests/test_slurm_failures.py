from pathlib import Path
import os
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from seqfeat.slurm_failures import diagnose_failure, read_stderr_tail, stderr_wait_seconds


class TestSlurmFailures(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.err = self.root / "worker.err"

    def classify(self, text, state="FAILED", code="1:0"):
        self.err.write_text(text)
        return diagnose_failure(state, code, self.err, shared_roots=[self.root])

    def test_idempotent_mkdir_directory_visible(self):
        path = self.root / "motifs"
        path.mkdir()
        text = f"Traceback (most recent call last):\n    mdir.mkdir(parents=True, exist_ok=True)\nFileExistsError: [Errno 17] File exists: '{path}'\n"
        self.assertEqual(self.classify(text).classification, "transient_shared_filesystem")
        self.assertEqual(self.classify(text.replace("exist_ok=True", "exist_ok=False")).classification, "software_or_runtime_error")
        path.rmdir()
        path.write_text("not a directory")
        self.assertEqual(self.classify(text).classification, "software_or_runtime_error")

    def test_missing_asset_needs_parent_evidence(self):
        path = self.root / "motif.meme"
        text = f"RuntimeError: Missing motif DB: {path}. Enable auto-download or install under assets/motifs/.\n"
        self.assertEqual(self.classify(text).classification, "software_or_runtime_error")
        path.write_text("")
        self.assertEqual(self.classify(text).classification, "software_or_runtime_error")
        path.write_text("MEME version 5\n")
        self.assertEqual(self.classify(text).classification, "transient_shared_filesystem")

    def test_deepbind_executable_and_sei_weights(self):
        exe = self.root / "deepbind"
        exe.write_text("binary")
        exe.chmod(0o644)
        text = f"RuntimeError: Missing DeepBind executable: {exe}\n"
        self.assertEqual(self.classify(text).classification, "software_or_runtime_error")
        exe.chmod(0o755)
        self.assertEqual(self.classify(text).classification, "transient_shared_filesystem")
        self.assertEqual(self.classify(f"RuntimeError: Missing required Sei asset: Sei weights: {exe}").classification,
                         "transient_shared_filesystem")

    def test_missing_path_not_traceback_path(self):
        path = self.root / "config.json"
        path.write_text("{}")
        self.assertEqual(self.classify(f"FileNotFoundError: [Errno 2] No such file or directory: '{path}'").classification,
                         "transient_shared_filesystem")
        self.assertEqual(self.classify("  File \"/projectsp/repo/seqfeat/pipeline.py\", line 1\n"
                                      "FileNotFoundError: [Errno 2] No such file or directory: '/tmp/missing'").classification,
                         "software_or_runtime_error")

    def test_strong_os_errors_and_authoritative_states(self):
        text = "OSError: [Errno 116] Stale file handle\n"
        self.assertEqual(self.classify(text).classification, "transient_shared_filesystem")
        self.assertEqual(self.classify(text, "OUT_OF_MEMORY").classification, "resource_oom")
        self.assertEqual(self.classify(text, "TIMEOUT").classification, "resource_timeout")
        self.assertEqual(self.classify(text, "CANCELLED").classification, "cancelled")
        self.assertEqual(self.classify(text, "PREEMPTED").classification, "transient_infrastructure")
        self.assertEqual(self.classify("", code="75:0").classification, "transient_shared_filesystem")
        self.assertEqual(self.classify("[ERROR] SEQFEAT TRANSIENT SHARED FILESYSTEM CONFIG READ FAILED: x").classification,
                         "transient_shared_filesystem")

    def test_permanent_dependencies_and_partial_traceback(self):
        for text in ("ModuleNotFoundError: No module named 'torch'",
                     "RuntimeError: dnashape requires R packages DNAshapeR and Biostrings.",
                     "PermissionError: [Errno 13] Permission denied: '/projectsp/asset'",
                     "RuntimeError: Missing DeepBind assets under /projectsp/asset. Enable auto-download"):
            diagnosis = self.classify(text + "\n")
            self.assertEqual(diagnosis.classification, "software_or_runtime_error")
            self.assertFalse(diagnosis.waitable)
        for text in ("", "Traceback (most recent call last):\n  File \"/projectsp/repo.py\", line 1\n", "warning only"):
            self.assertTrue(self.classify(text).waitable)
        self.err.unlink()
        self.assertEqual(diagnose_failure("FAILED", "1:0", self.err).stderr_status, "missing")

    def test_bounded_tail_and_wait_settings(self):
        self.err.write_text("a" * 100000 + "\nRuntimeError: visible tail\n")
        text, status = read_stderr_tail(self.err)
        self.assertEqual(status, "visible")
        self.assertLessEqual(len(text), 65536)
        self.assertTrue(text.endswith("RuntimeError: visible tail\n"))
        with patch.dict(os.environ, {"SEQFEAT_SLURM_STDERR_WAIT": "0"}):
            self.assertEqual(stderr_wait_seconds(), 0)
        with patch.dict(os.environ, {"SEQFEAT_SLURM_STDERR_WAIT": "-1"}):
            with self.assertRaises(ValueError):
                stderr_wait_seconds()
