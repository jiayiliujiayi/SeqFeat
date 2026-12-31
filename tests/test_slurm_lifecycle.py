"""No live Slurm or feature assets required."""
from __future__ import annotations

import json
import signal
import subprocess
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

from seqfeat.slurm_lifecycle import SlurmLifecycle, current_lifecycle


class FakeSlurm:
    def __init__(self):
        self.jobs = {"999": "some-other-workflow"}
        self.next_id = 100
        self.cancelled = []
        self.reject = False
        self.ambiguous = False
        self.fail_queue = False
        self.fail_cancel = False
        self.signal_owner = None

    def run(self, cmd, **kwargs):
        if cmd[0] == "sbatch":
            if self.reject:
                raise subprocess.CalledProcessError(1, cmd, stderr="QOSMaxSubmitJobPerUserLimit")
            job = str(self.next_id)
            self.next_id += 1
            token = next(x.split("=", 1)[1] for x in cmd if x.startswith("--comment="))
            assert "--parsable" in cmd
            self.jobs[job] = token
            if self.signal_owner:
                self.signal_owner._on_signal(signal.SIGTERM, None)
            if self.ambiguous:
                return subprocess.CompletedProcess(cmd, 0, stdout="broken response", stderr="")
            return subprocess.CompletedProcess(cmd, 0, stdout=job+"\n", stderr="")
        if cmd[0] == "squeue":
            if self.fail_queue:
                raise subprocess.CalledProcessError(1, cmd, stderr="controller unavailable")
            return subprocess.CompletedProcess(cmd, 0, stdout="".join(
                f"{job}|{token}\n" for job, token in self.jobs.items()), stderr="")
        if cmd[0] == "scancel":
            self.cancelled += cmd[1:]
            if self.fail_cancel:
                raise subprocess.CalledProcessError(1, cmd, stderr="cancel failed")
            for job in cmd[1:]:
                self.jobs.pop(job, None)
            return subprocess.CompletedProcess(cmd, 0, stdout="", stderr="")
        raise AssertionError(cmd)


class TestSlurmLifecycle(unittest.TestCase):
    def setUp(self):
        self.tmp = TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.fake = FakeSlurm()
        patcher = patch("seqfeat.slurm_lifecycle.subprocess.run", side_effect=self.fake.run)
        patcher.start()
        self.addCleanup(patcher.stop)
        self.owner = self.new_owner()

    def new_owner(self):
        return SlurmLifecycle(Path(self.tmp.name), "case", cleanup_seconds=0)

    def submit(self, name="feature"):
        return current_lifecycle().submit(["sbatch", "--job-name", name, "--wrap", "true"], job_name=name)

    def journal(self, owner=None):
        return json.loads((owner or self.owner).path.read_text())

    def terminal(self, job, state):
        self.fake.jobs.pop(job)
        current_lifecycle().terminal(job, state)

    def test_success_no_cancel(self):
        with self.owner:
            j = self.submit()
            self.assertEqual(self.journal()["jobs"][j]["state"], "SUBMITTED")
            self.terminal(j, "COMPLETED")
            self.owner.finish(0)
        self.assertEqual(self.fake.cancelled, [])
        self.assertEqual(self.journal()["phase"], "complete")

    def test_fatal_child_preserves_exception_and_cancels_only_owned(self):
        with self.assertRaisesRegex(RuntimeError, "child failed"):
            with self.owner:
                j1, j2 = self.submit(), self.submit()
                self.terminal(j1, "FAILED")
                raise RuntimeError("child failed")
        self.assertEqual(self.fake.cancelled, [j2])
        self.assertEqual(self.fake.jobs, {"999": "some-other-workflow"})
        self.assertEqual(self.journal()["phase"], "aborted")

    def test_preemption_retry_then_success(self):
        with self.owner:
            old = self.submit()
            self.terminal(old, "PREEMPTED")
            new = self.submit()
            self.terminal(new, "COMPLETED")
            self.owner.finish(0)
        self.assertEqual(self.fake.cancelled, [])
        self.assertEqual(self.journal()["jobs"][old]["state"], "PREEMPTED")

    def test_submission_rejection_cancels_previously_accepted_jobs(self):
        with self.assertRaises(subprocess.CalledProcessError):
            with self.owner:
                j1 = self.submit("postprocess")
                self.fake.reject = True
                self.submit("merge")
        self.assertEqual(self.fake.cancelled, [j1])
        self.assertEqual(self.journal()["phase"], "aborted")

    def test_nonzero_return_cleans(self):
        with self.owner:
            j1 = self.submit()
            self.owner.finish(2)
        self.assertEqual(self.fake.cancelled, [j1])

    def test_handoff_is_durable_and_blocks_reuse_while_live(self):
        with self.owner:
            j1 = self.submit("postprocess")
            j2 = self.submit("merge")
            self.owner.handoff({j1, j2})
            self.owner.finish(0)
        self.assertEqual(self.fake.cancelled, [])
        self.assertEqual(self.journal()["phase"], "handoff")
        with self.assertRaisesRegex(RuntimeError, "live or uncertain"):
            with self.new_owner():
                self.fail("must not enter")
        self.fake.jobs.pop(j1)
        self.fake.jobs.pop(j2)
        with self.new_owner() as subsequent:
            subsequent.finish(0)

    def test_handoff_then_error_cancels_chain(self):
        with self.assertRaisesRegex(RuntimeError, "handoff failed"):
            with self.owner:
                j1, j2 = self.submit(), self.submit()
                self.owner.handoff({j1, j2})
                raise RuntimeError("handoff failed")
        self.assertEqual(set(self.fake.cancelled), {j1, j2})

    def test_sigterm_during_submit_registers_before_cleanup(self):
        with self.assertRaises(SystemExit) as cm:
            with self.owner:
                self.fake.signal_owner = self.owner
                self.submit()
        self.assertEqual(cm.exception.code, 143)
        self.assertEqual(self.fake.cancelled, ["100"])
        self.assertIn("100", self.journal()["jobs"])

    def test_ambiguous_ack_recovers_token_and_blocks_restart(self):
        with self.assertRaisesRegex(RuntimeError, "Unexpected sbatch"):
            with self.owner:
                self.fake.ambiguous = True
                self.submit()
        self.assertEqual(self.fake.cancelled, ["100"])
        self.assertEqual(self.journal()["phase"], "cleanup_pending")
        self.assertIsNotNone(self.journal()["intent"])
        with self.assertRaisesRegex(RuntimeError, "live or uncertain"):
            with self.new_owner():
                self.fail("must not enter")

    def test_unconfirmed_cancel_blocks_restart(self):
        with self.assertRaisesRegex(RuntimeError, "original"):
            with self.owner:
                j = self.submit()
                self.fake.fail_cancel = True
                raise RuntimeError("original")
        self.assertIn(j, self.fake.jobs)
        self.assertEqual(self.journal()["phase"], "cleanup_pending")
        with self.assertRaisesRegex(RuntimeError, "live or uncertain"):
            with self.new_owner():
                self.fail("must not enter")

    def test_queue_unavailable_still_requests_known_cancellation(self):
        with self.assertRaisesRegex(RuntimeError, "original"):
            with self.owner:
                j = self.submit()
                self.fake.fail_queue = True
                raise RuntimeError("original")
        self.assertEqual(self.fake.cancelled, [j])
        self.assertEqual(self.journal()["phase"], "cleanup_pending")

    def test_concurrent_parent_lock(self):
        with self.owner:
            with self.assertRaisesRegex(RuntimeError, "Another SeqFeat parent"):
                with self.new_owner():
                    self.fail("must not enter")
            self.owner.finish(0)

    def test_success_cannot_leave_unowned_handoff(self):
        with self.assertRaisesRegex(RuntimeError, "unaccounted"):
            with self.owner:
                j = self.submit()
                self.owner.finish(0)
        self.assertEqual(self.fake.cancelled, [j])
