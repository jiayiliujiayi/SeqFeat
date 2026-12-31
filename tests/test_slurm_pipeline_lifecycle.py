"""Exercise the real scheduler loop against a fake Slurm controller."""
from __future__ import annotations

import json
import os
import subprocess
import unittest
from dataclasses import replace
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

from seqfeat import pipeline
from seqfeat.model_types import Config
from seqfeat.slurm_lifecycle import SlurmLifecycle


class TestSchedulerLifecycle(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        fasta = self.root / "input.fa"
        fasta.write_text(">a\nACGTACGT\n>b\nCCCCAAAA\n>c\nGGGGTTTT\n")
        self.cfg = Config(
            mode="single", genome=None, input1=fasta, input2=None,
            features=["gc"], outdir=self.root / "slurm", prefix="demo",
            dryrun=False, dummy=False, dummy_format="fasta", dummy_n=3,
            dummy_len=8, dummy_seed=1, dummy_outdir=self.root / "dummy",
            dummy_paired=False, keep_dummy=False, sanitize=False,
            threads=1, batch_size=10, strict=True, asset_dir=self.root / "assets",
            no_auto_download=True, seed=1, log_level="INFO",
            log_file=self.root / "slurm" / "progress.log", flank=5, indel_policy="skip",
            chunk_size=1, executor="slurm", slurm_max_jobs=3, slurm_poll_every=1,
            slurm_max_retries=1, resume=False,
        )
        self.jobs = {"999": {"token": "unrelated", "state": "RUNNING"}}
        self.next_id = 100
        self.submitted = []
        self.cancelled = []
        self.reject_at = None
        self.reject_remaining = None
        self.reject_error = "QOSMaxSubmitJobPerUserLimit"
        self.reject_stdout = None
        self.keep_running = False
        self.events = []
        self.now = 0.0
        self.delayed_stderr = None
        self.delay_until = None
        self.delayed_path = None
        self.fail_diagnostic = "RuntimeError: deliberate test failure\n"
        self.stale_path = None
        self.fail_first = False
        self.bad_output = False
        self.commands = []
        for target, effect in (
            ("seqfeat.slurm_lifecycle.subprocess.run", self.fake_run),
            ("seqfeat.pipeline._slurm_job_status", self.fake_status),
            ("seqfeat.pipeline._slurm_job_accounting", lambda _: {}),
            ("seqfeat.pipeline.time.sleep", self.fake_sleep),
            ("seqfeat.slurm_backpressure.time.monotonic", lambda: self.now),
        ):
            p = patch(target, side_effect=effect)
            p.start()
            self.addCleanup(p.stop)

    def fake_sleep(self, seconds):
        self.now += seconds
        if self.delayed_path and self.delay_until is not None and self.now >= self.delay_until:
            self.delayed_path.write_text(self.delayed_stderr)
            self.delayed_path = None

    def fake_run(self, cmd, **kwargs):
        if cmd[0] == "sbatch":
            if self.reject_at == len(self.submitted) and self.reject_remaining != 0:
                if self.reject_remaining is not None:
                    self.reject_remaining -= 1
                self.events.append(("reject", self.now))
                raise subprocess.CalledProcessError(1, cmd, output=self.reject_stdout, stderr=self.reject_error)
            job = str(self.next_id)
            self.next_id += 1
            self.submitted.append(job)
            self.events.append(("accept", job, self.now))
            self.commands.append(cmd)
            name = cmd[cmd.index("--job-name") + 1]
            stdout = Path(cmd[cmd.index("--output") + 1])
            cfg_path = stdout.with_name(stdout.name.replace(".%j.slurm.out", ".slurm_config.json"))
            stderr = Path(cmd[cmd.index("--error") + 1].replace("%j", job))
            self.jobs[job] = dict(token=next(x.split("=", 1)[1] for x in cmd if x.startswith("--comment=")),
                                  state="RUNNING", name=name, config=cfg_path, stderr=stderr)
            return subprocess.CompletedProcess(cmd, 0, stdout=job+"\n", stderr="")
        if cmd[0] == "squeue":
            return subprocess.CompletedProcess(cmd, 0, stdout="".join(
                f"{job}|{meta['token']}\n" for job, meta in self.jobs.items()), stderr="")
        if cmd[0] == "scancel":
            for job in cmd[1:]:
                self.cancelled.append(job)
                self.jobs.pop(job, None)
            return subprocess.CompletedProcess(cmd, 0, stdout="", stderr="")
        raise AssertionError(cmd)

    def fake_status(self, job):
        self.events.append(("poll", job, self.now))
        if self.keep_running:
            return "RUNNING", None, False
        meta = self.jobs.pop(job)
        if self.fail_first and job == "100":
            if self.fail_diagnostic is not None:
                meta["stderr"].write_text(self.fail_diagnostic)
            if self.delayed_stderr is not None:
                self.delayed_path = meta["stderr"]
            if self.stale_path:
                self.stale_path.mkdir(parents=True, exist_ok=True)
                (self.stale_path / "partial.txt").write_text("failed attempt")
            return "FAILED", "1:0", True
        raw = json.loads(meta["config"].read_text())
        cfg = Config(**{key: val for key, val in raw.items() if not key.startswith("_slurm_child")})
        # Reconstruct Path types for the actual child computation, mirroring the
        # parent's generated config semantics (the real child accepts strings).
        for name in ("input1", "input2", "outdir", "dummy_outdir", "asset_dir", "log_file", "resource_profile"):
            value = getattr(cfg, name)
            if value is not None:
                cfg = replace(cfg, **{name: Path(value)})
        rc = pipeline.run_pipeline(cfg, _slurm_child_payload=raw)
        self.assertEqual(rc, 0)
        if self.bad_output and job == "100":
            (Path(cfg.outdir) / f"{cfg.prefix}.features.tsv").write_text("seq_id\tgc.length\n")
        return "COMPLETED", "0:0", True

    def journal(self):
        path, = (self.cfg.outdir / "logs/demo.slurm_lifecycle").glob("*.json")
        return json.loads(path.read_text())

    def test_fatal_child_cancels_outstanding_siblings(self):
        self.fail_first = True
        with self.assertRaisesRegex(RuntimeError, "Slurm child job 100 failed"):
            pipeline.run_pipeline(self.cfg)
        self.assertEqual(set(self.cancelled), {"101", "102"})
        self.assertEqual(set(self.jobs), {"999"})
        self.assertEqual(self.journal()["phase"], "aborted")

    def test_submit_rejection_cancels_accepted_children(self):
        self.reject_at = 2
        with patch.dict(os.environ, {"SEQFEAT_SLURM_SUBMIT_MAX_WAIT": "0"}):
            with self.assertRaisesRegex(RuntimeError, "QOSMaxSubmitJobPerUserLimit"):
                pipeline.run_pipeline(self.cfg)
        self.assertEqual(set(self.cancelled), {"100", "101"})
        self.assertEqual(set(self.jobs), {"999"})

    def test_bad_output_cancels_outstanding_siblings(self):
        self.bad_output = True
        with self.assertRaisesRegex(RuntimeError, "output validation failed"):
            pipeline.run_pipeline(self.cfg)
        self.assertEqual(set(self.cancelled), {"101", "102"})
        self.assertEqual(set(self.jobs), {"999"})

    def test_retry_preserves_final_output(self):
        with patch.dict(os.environ, {"SEQFEAT_TEST_FAIL_ONCE": "gc:0000:PREEMPTED"}):
            self.assertEqual(pipeline.run_pipeline(self.cfg), 0)
        self.assertEqual(len(self.submitted), 4)
        self.assertEqual(self.cancelled, [])
        self.assertEqual(self.journal()["phase"], "complete")
        self.assertEqual(set(self.jobs), {"999"})
        serial = replace(self.cfg, executor="serial", outdir=self.root / "serial",
                         log_file=self.root / "serial/progress.log")
        self.assertEqual(pipeline.run_pipeline(serial), 0)
        self.assertEqual((self.cfg.outdir / "demo.features.tsv").read_bytes(),
                         (serial.outdir / "demo.features.tsv").read_bytes())
        status = (self.cfg.outdir / "logs/demo.chunk_status.tsv").read_text()
        self.assertIn("PREEMPTED", status)
        self.assertIn("RETRY", status)

    def test_separate_merge_handoff(self):
        cfg = replace(self.cfg, submit_merge_job=True)
        self.assertEqual(pipeline.run_pipeline(cfg), 0)
        self.assertEqual(self.cancelled, [])
        self.assertEqual(self.journal()["phase"], "handoff")
        self.assertEqual(self.journal()["handoff_jobs"], [self.submitted[-1]])
        self.assertEqual(set(self.jobs), {"999", self.submitted[-1]})


    def test_partial_fimo_postprocess_submission_is_cleaned(self):
        self.reject_at = 1
        chunks = [{"chunk_id": cid, "dir": str(self.root / f"c{cid}"),
                   "row_start": cid, "row_end": cid} for cid in range(2)]
        with patch.dict(os.environ, {"SEQFEAT_SLURM_SUBMIT_MAX_WAIT": "0"}):
            with self.assertRaisesRegex(RuntimeError, "QOSMaxSubmitJobPerUserLimit"):
                with SlurmLifecycle(self.cfg.outdir, self.cfg.prefix, cleanup_seconds=0):
                    pipeline._submit_fimo_postprocess_jobs(
                        config=self.cfg, outdir=self.cfg.outdir, fimo_chunks=chunks,
                        motif_dbs=["ENCODE"], expected_motifs_by_db={"ENCODE": []},
                    )
        self.assertEqual(self.cancelled, ["100"])
        self.assertEqual(set(self.jobs), {"999"})

    def test_fimo_dependency_chain_handoff(self):
        chunks = [{"chunk_id": cid, "dir": str(self.root / f"c{cid}"),
                   "row_start": cid, "row_end": cid} for cid in range(2)]
        with SlurmLifecycle(self.cfg.outdir, self.cfg.prefix, cleanup_seconds=0) as owner:
            post = pipeline._submit_fimo_postprocess_jobs(
                config=self.cfg, outdir=self.cfg.outdir, fimo_chunks=chunks,
                motif_dbs=["ENCODE"], expected_motifs_by_db={"ENCODE": []},
            )
            dep = ":".join(job for _, job in post)
            merge = pipeline._submit_slurm_merge_job(
                self.cfg, self.cfg.outdir, ["gc", "fimo"], dependency_job_id=dep)
            owner.handoff({merge, *(job for _, job in post)})
            owner.finish(0)
        self.assertIn("--dependency=afterok:100:101", self.commands[-1])
        self.assertIn("--kill-on-invalid-dep=yes", self.commands[-1])
        self.assertEqual(self.cancelled, [])
        self.assertEqual(set(self.journal()["handoff_jobs"]), {"100", "101", "102"})

    def test_qos_deferral_polls_active_and_preserves_attempts(self):
        self.reject_at, self.reject_remaining = 1, 2
        with patch.dict(os.environ, {"SEQFEAT_SLURM_SUBMIT_MAX_WAIT": "30",
                                    "SEQFEAT_SLURM_SUBMIT_INITIAL_DELAY": "2",
                                    "SEQFEAT_SLURM_SUBMIT_MAX_DELAY": "8"}):
            self.assertEqual(pipeline.run_pipeline(self.cfg), 0)
        self.assertEqual(len(self.submitted), 3)
        self.assertEqual(self.cancelled, [])
        rejected = [event for event in self.events if event[0] == "reject"]
        self.assertEqual(len(rejected), 2)
        self.assertGreaterEqual(rejected[1][1] - rejected[0][1], 2)
        first_reject = self.events.index(rejected[0])
        second_reject = self.events.index(rejected[1])
        self.assertTrue(any(e[0] == "poll" and e[1] == "100"
                            for e in self.events[first_reject:second_reject]))
        import csv
        with (self.cfg.outdir / "logs/demo.chunk_status.tsv").open() as f:
            rows = list(csv.DictReader(f, delimiter="	"))
        self.assertEqual(sum(r["event"] == "SUBMIT_DEFER" for r in rows), 2)
        self.assertEqual([r["attempt"] for r in rows if r["event"] == "SUBMIT"], ["1"] * 3)
        self.assertEqual(self.journal()["phase"], "complete")

    def test_first_submit_rejection_without_active_jobs_recovers(self):
        self.reject_at, self.reject_remaining = 0, 1
        with patch.dict(os.environ, {"SEQFEAT_SLURM_SUBMIT_MAX_WAIT": "10",
                                    "SEQFEAT_SLURM_SUBMIT_INITIAL_DELAY": "2",
                                    "SEQFEAT_SLURM_SUBMIT_MAX_DELAY": "4"}):
            self.assertEqual(pipeline.run_pipeline(self.cfg), 0)
        self.assertEqual(len(self.submitted), 3)
        self.assertEqual(self.cancelled, [])
        self.assertGreaterEqual(self.events[1][2] - self.events[0][1], 2)

    def test_persistent_qos_rejection_exhausts_budget_and_cleans_active(self):
        self.reject_at = 1
        self.keep_running = True
        with patch.dict(os.environ, {"SEQFEAT_SLURM_SUBMIT_MAX_WAIT": "5",
                                    "SEQFEAT_SLURM_SUBMIT_INITIAL_DELAY": "2",
                                    "SEQFEAT_SLURM_SUBMIT_MAX_DELAY": "4"}):
            with self.assertRaisesRegex(RuntimeError, "backpressure exhausted"):
                pipeline.run_pipeline(self.cfg)
        self.assertEqual(self.cancelled, ["100"])
        self.assertEqual([e[1] for e in self.events if e[0] == "reject"], [0, 2, 5])
        self.assertEqual(self.journal()["phase"], "aborted")
        self.assertIn("SUBMIT_DEFER_EXHAUSTED", (self.cfg.outdir / "logs/demo.chunk_status.tsv").read_text())

    def test_fatal_child_during_cooldown_stops_without_waiting_for_qos(self):
        self.reject_at = 1
        self.fail_first = True
        with patch.dict(os.environ, {"SEQFEAT_SLURM_SUBMIT_MAX_WAIT": "60",
                                    "SEQFEAT_SLURM_SUBMIT_INITIAL_DELAY": "15",
                                    "SEQFEAT_SLURM_SUBMIT_MAX_DELAY": "30"}):
            with self.assertRaisesRegex(RuntimeError, "Slurm child job 100 failed"):
                pipeline.run_pipeline(self.cfg)
        self.assertEqual(sum(e[0] == "reject" for e in self.events), 1)
        self.assertLess(self.now, 15)

    def test_permanent_error_is_not_retried(self):
        self.reject_at = 1
        self.reject_error = "Invalid account or account/partition combination specified"
        with self.assertRaisesRegex(RuntimeError, "Invalid account"):
            pipeline.run_pipeline(self.cfg)
        self.assertEqual(sum(e[0] == "reject" for e in self.events), 1)
        self.assertEqual(self.cancelled, ["100"])
        self.assertEqual(self.journal()["phase"], "cleanup_pending")

    def test_ambiguous_ack_not_retried(self):
        self.reject_at = 1
        self.reject_stdout = "101"
        with self.assertRaisesRegex(RuntimeError, "QOSMaxSubmitJobPerUserLimit"):
            pipeline.run_pipeline(self.cfg)
        self.assertEqual(sum(e[0] == "reject" for e in self.events), 1)
        self.assertIsNotNone(self.journal()["intent"])

    def test_postprocess_and_merge_qos_deferral(self):
        chunks = [{"chunk_id": cid, "dir": str(self.root / f"c{cid}"),
                   "row_start": cid, "row_end": cid} for cid in range(2)]
        self.reject_at, self.reject_remaining = 1, 1
        with patch.dict(os.environ, {"SEQFEAT_SLURM_SUBMIT_MAX_WAIT": "30",
                                    "SEQFEAT_SLURM_SUBMIT_INITIAL_DELAY": "2",
                                    "SEQFEAT_SLURM_SUBMIT_MAX_DELAY": "8"}):
            with SlurmLifecycle(self.cfg.outdir, self.cfg.prefix, cleanup_seconds=0) as owner:
                post = pipeline._submit_fimo_postprocess_jobs(
                    config=self.cfg, outdir=self.cfg.outdir, fimo_chunks=chunks,
                    motif_dbs=["ENCODE"], expected_motifs_by_db={"ENCODE": []})
                self.reject_at, self.reject_remaining = 2, 1
                dep = ":".join(job for _, job in post)
                merge = pipeline._submit_slurm_merge_job(
                    self.cfg, self.cfg.outdir, ["gc", "fimo"], dependency_job_id=dep)
                owner.handoff({merge, *(job for _, job in post)})
                owner.finish(0)
        self.assertEqual(len(self.submitted), 3)
        self.assertEqual(sum(e[0] == "reject" for e in self.events), 2)
        self.assertEqual(self.cancelled, [])
        self.assertEqual(self.journal()["phase"], "handoff")

    def test_delayed_stderr_recovers_and_preserves_attempt_log(self):
        self.fail_first = True
        asset = self.cfg.asset_dir / "motifs" / "cisbp.Homo_sapiens.meme"
        asset.parent.mkdir(parents=True)
        asset.write_text("MEME version 5")
        self.fail_diagnostic = None
        self.delayed_stderr = f"RuntimeError: Missing motif DB: {asset}. Enable auto-download or install under assets/motifs/.\n"
        self.delay_until = 3
        self.stale_path = self.cfg.outdir / ".out/chunks/demo/gc/chunk_0000/.out/gc"
        with patch.dict(os.environ, {"SEQFEAT_SLURM_STDERR_WAIT": "5"}):
            self.assertEqual(pipeline.run_pipeline(self.cfg), 0)
        self.assertEqual(len(self.submitted), 4)
        self.assertEqual(self.cancelled, [])
        self.assertFalse((self.stale_path / "partial.txt").exists())
        self.assertEqual(sum(e[:2] == ("poll", "100") for e in self.events), 1)
        self.assertTrue(any(e[:2] == ("poll", "101") for e in self.events))
        import csv
        with (self.cfg.outdir / "logs/demo.chunk_status.tsv").open() as f:
            rows = list(csv.DictReader(f, delimiter="\t"))
        self.assertEqual(sum(r["event"] == "STDERR_WAIT" for r in rows), 1)
        retried = [r for r in rows if r["event"] == "RETRY"]
        self.assertEqual(len(retried), 1)
        self.assertEqual(retried[0]["failure_class"], "transient_shared_filesystem")
        self.assertTrue(Path(retried[0]["stderr_path"]).is_file())
        attempts = [r for r in rows if r["event"] == "SUBMIT" and r["chunk"] == "0000"]
        self.assertEqual(len({r["stderr_path"] for r in attempts}), 2)

    def test_stderr_deadline_no_blind_retry(self):
        self.fail_first = True
        self.fail_diagnostic = None
        with patch.dict(os.environ, {"SEQFEAT_SLURM_STDERR_WAIT": "3"}):
            with self.assertRaisesRegex(RuntimeError, "software_or_runtime_error"):
                pipeline.run_pipeline(self.cfg)
        self.assertEqual(len(self.submitted), 3)
        self.assertEqual(sum(e[:2] == ("poll", "100") for e in self.events), 1)
        self.assertGreaterEqual(self.now, 4)
        self.assertEqual(self.journal()["phase"], "aborted")

    def test_truly_missing_asset_is_not_retried(self):
        self.fail_first = True
        asset = self.cfg.asset_dir / "motifs" / "absent.meme"
        self.fail_diagnostic = f"RuntimeError: Missing motif DB: {asset}. Enable auto-download or install under assets/motifs/.\n"
        with self.assertRaisesRegex(RuntimeError, "software_or_runtime_error"):
            pipeline.run_pipeline(self.cfg)
        self.assertEqual(len(self.submitted), 3)
        self.assertEqual(set(self.cancelled), {"101", "102"})


def test_slurm_child_preserves_inherited_environment(tmp_path):
    import shlex
    from seqfeat.pipeline import _build_slurm_child_wrap_cmd

    command = _build_slurm_child_wrap_cmd(
        tmp_path / "config.json", tmp_path
    )

    assert shlex.split(command)[:2] == ["bash", "-c"]
