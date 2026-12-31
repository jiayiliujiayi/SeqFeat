from __future__ import annotations

import os
import subprocess
import unittest
from unittest.mock import patch

from seqfeat.slurm_backpressure import (
    BackpressureSettings, SubmissionBackpressure, SubmissionDeferred,
    is_qos_submit_rejection,
)


class TestSubmissionBackpressure(unittest.TestCase):
    def test_only_explicit_confirmed_rejection(self):
        exc = subprocess.CalledProcessError(
            1, ["sbatch"], stderr="sbatch: error: QOSMaxSubmitJobPerUserLimit\n"
                                     "sbatch: error: Batch job submission failed: Job violates accounting/QOS policy"
        )
        self.assertTrue(is_qos_submit_rejection(exc))
        for rc, stdout, stderr in (
            (1, "", "Invalid account"),
            (1, "", "Job violates accounting/QOS policy"),
            (1, "123", "QOSMaxSubmitJobPerUserLimit"),
            (-15, "", "QOSMaxSubmitJobPerUserLimit"),
            (1, "", "notQOSMaxSubmitJobPerUserLimit"),
        ):
            self.assertFalse(is_qos_submit_rejection(
                subprocess.CalledProcessError(rc, ["sbatch"], output=stdout, stderr=stderr)))

    def test_exponential_cap_and_reset(self):
        clock = [0.]
        gate = SubmissionBackpressure(BackpressureSettings(100, 2, 5))
        self.assertTrue(gate.ready())
        with patch("seqfeat.slurm_backpressure.time.monotonic", side_effect=lambda: clock[0]):
            for delay in [2, 4, 5, 5]:
                self.assertEqual(gate.defer(SubmissionDeferred("QOSMaxSubmitJobPerUserLimit")), delay)
                self.assertFalse(gate.ready())
                clock[0] += delay
                self.assertTrue(gate.ready())
            gate.accepted()
            self.assertEqual(gate.defer(SubmissionDeferred("limit")), 2)

    def test_deadline_truncates_last_wait(self):
        clock = [0.]
        gate = SubmissionBackpressure(BackpressureSettings(5, 2, 10))
        with patch("seqfeat.slurm_backpressure.time.monotonic", side_effect=lambda: clock[0]):
            self.assertEqual(gate.defer(SubmissionDeferred("limit")), 2)
            clock[0] = 2
            self.assertEqual(gate.defer(SubmissionDeferred("limit")), 3)
            clock[0] = 5
            with self.assertRaisesRegex(RuntimeError, "exhausted"):
                gate.defer(SubmissionDeferred("limit"))

    def test_disabled_and_invalid_settings(self):
        with self.assertRaisesRegex(RuntimeError, "exhausted"):
            SubmissionBackpressure(BackpressureSettings(0)).defer(SubmissionDeferred("limit"))
        with patch.dict(os.environ, {"SEQFEAT_SLURM_SUBMIT_MAX_WAIT": "bad"}):
            with self.assertRaisesRegex(ValueError, "must be an integer"):
                BackpressureSettings.from_env()
        with self.assertRaises(ValueError):
            BackpressureSettings(10, 5, 2)
