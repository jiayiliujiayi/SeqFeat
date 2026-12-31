"""Ownership and failure cleanup for one SeqFeat Slurm orchestration.

The journal is independent of chunk_status.tsv (which is best-effort).
Only local, ordinary Slurm batch jobs submitted by this run are owned.
"""
from __future__ import annotations

import fcntl
import json
import logging
import os
import pwd
import re
import signal
import subprocess
import tempfile
import threading
import time
import uuid
from contextvars import ContextVar
from pathlib import Path

from .slurm_backpressure import is_qos_submit_rejection

log = logging.getLogger(__name__)
_CURRENT: ContextVar[SlurmLifecycle | None] = ContextVar("slurm_lifecycle", default=None)
_JOB_ID = re.compile(r"[0-9]+")
_TOKEN = re.compile(r"seqfeat:[0-9a-f]{32}")


def current_lifecycle() -> SlurmLifecycle:
    owner = _CURRENT.get()
    if owner is None:
        raise RuntimeError("Slurm submission attempted outside SeqFeat lifecycle scope")
    return owner


def _atomic_json(path: Path, data: dict) -> None:
    # Same-filesystem rename; persist before exposing a new submission.
    fd, name = tempfile.mkstemp(prefix=".journal-", dir=path.parent)
    try:
        with os.fdopen(fd, "w", encoding="utf-8") as fh:
            json.dump(data, fh, indent=2)
            fh.write("\n")
            fh.flush()
            os.fsync(fh.fileno())
        os.replace(name, path)
        dfd = os.open(path.parent, os.O_RDONLY | os.O_DIRECTORY)
        try:
            os.fsync(dfd)
        finally:
            os.close(dfd)
    finally:
        Path(name).unlink(missing_ok=True)


def _owned_in_queue(token: str) -> set[str]:
    """Discover only ordinary jobs carrying this exact unique comment."""
    if not _TOKEN.fullmatch(token):
        raise ValueError("Invalid SeqFeat ownership token")
    result = subprocess.run(
        ["squeue", "--noheader", "--user", pwd.getpwuid(os.getuid()).pw_name, "--format=%i|%k"],
        check=True, capture_output=True, text=True, timeout=15,
    )
    jobs = set()
    for line in result.stdout.splitlines():
        job, sep, comment = line.strip().partition("|")
        if sep and comment.strip() == token:
            if not _JOB_ID.fullmatch(job.strip()):
                raise RuntimeError(f"Unexpected nonordinary SeqFeat job ID: {job!r}")
            jobs.add(job.strip())
    return jobs


class SlurmLifecycle:
    """Exclusive owner of child jobs until terminal or explicitly handed off."""

    def __init__(self, outdir: Path, prefix: str, *, cleanup_seconds: float = 45):
        self.directory = Path(outdir) / "logs" / f"{prefix}.slurm_lifecycle"
        self.token = "seqfeat:" + uuid.uuid4().hex
        self.path = self.directory / (self.token.split(":")[1] + ".json")
        self.cleanup_seconds = cleanup_seconds
        self.data = {
            "version": 1, "prefix": prefix, "token": self.token,
            "parent_job": os.getenv("SLURM_JOB_ID"), "pid": os.getpid(),
            "phase": "running", "intent": None, "jobs": {},
        }
        self._lock = None
        self._context = None
        self._handlers = {}
        self._requested_signal = None
        self._critical = False
        self._handoff = None
        self._submission_attempted = False

    def _save(self):
        _atomic_json(self.path, self.data)

    def _check_previous(self):
        for path in sorted(self.directory.glob("*.json")):
            prior = json.loads(path.read_text())
            if prior.get("version") != 1 or not _TOKEN.fullmatch(str(prior.get("token", ""))):
                raise RuntimeError(f"Unrecognized lifecycle journal: {path}")
            if prior.get("phase") in {"complete", "aborted"} and not prior.get("intent"):
                continue
            # Do not auto-cancel previous invocations or silently overwrite them.
            live = _owned_in_queue(prior["token"])
            if live or prior.get("intent"):
                raise RuntimeError(
                    f"Previous SeqFeat workflow has live or uncertain submissions: "
                    f"jobs={sorted(live)} journal={path}. Resolve before reusing output."
                )

    def _on_signal(self, signum, _frame):
        self._requested_signal = signum
        if not self._critical:
            raise SystemExit(128 + signum)

    def _check_signal(self):
        if self._requested_signal is not None:
            raise SystemExit(128 + self._requested_signal)

    def __enter__(self):
        self.directory.mkdir(parents=True, exist_ok=True)
        self._lock = (self.directory / "owner.lock").open("a+")
        try:
            try:
                fcntl.flock(self._lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
            except BlockingIOError as exc:
                raise RuntimeError(f"Another SeqFeat parent owns {self.directory}") from exc
            self._check_previous()
            self._save()
            self._context = _CURRENT.set(self)
            if threading.current_thread() is threading.main_thread():
                for sig in (signal.SIGINT, signal.SIGTERM):
                    self._handlers[sig] = signal.signal(sig, self._on_signal)
            return self
        except BaseException:
            self._release()
            raise

    def _release(self):
        for sig, previous in self._handlers.items():
            signal.signal(sig, previous)
        self._handlers.clear()
        if self._context is not None:
            _CURRENT.reset(self._context)
            self._context = None
        if self._lock is not None:
            self._lock.close()
            self._lock = None

    @staticmethod
    def _check_options(command: list[str]):
        # Ownership is local to one cluster and one ordinary job per sbatch.
        # Reject incompatible user overrides rather than lose track of jobs.
        for arg in command[1:]:
            if arg == "--wrap":
                break
            if arg.split("=", 1)[0] in {
                "--comment", "--clusters", "--array", "--wait", "--het-group",
                "--wrap", "--export-file",
            } or arg == ":" or re.match(r"^-(?:M|a|W)", arg):
                raise ValueError(f"Unsupported Slurm lifecycle submission option: {arg}")
        for key in ("SBATCH_CLUSTERS", "SLURM_CLUSTERS", "SBATCH_ARRAY_INX", "SBATCH_WAIT"):
            if os.environ.get(key):
                raise ValueError(f"Unset {key} for SeqFeat local ordinary Slurm jobs")

    def submit(self, command: list[str], *, job_name: str) -> str:
        self._check_options(command)
        self._check_signal()
        # Defer handled interrupt/termination until the sbatch result has been
        # registered. Never pass a masked signal disposition to the worker.
        self._critical = True
        try:
            self._check_signal()
            self.data["intent"] = {"job_name": job_name, "time": time.time()}
            self._save()
            pos = command.index("--wrap")
            cmd = command[:pos] + ["--parsable", f"--comment={self.token}"] + command[pos:]
            self._submission_attempted = True
            try:
                result = subprocess.run(cmd, check=True, capture_output=True, text=True, timeout=60)
            except FileNotFoundError:
                self.data["intent"] = None
                self._save()
                raise
            except subprocess.CalledProcessError as exc:
                # A normal CLI rejection does not return a job ID. If the
                # client was interrupted, its acknowledgement is uncertain.
                if self._requested_signal is None and is_qos_submit_rejection(exc):
                    self.data["intent"] = None
                    self._save()
                raise
            # A timeout/unparseable response is ambiguous: retain the intent.
            raw = result.stdout.strip()
            if not _JOB_ID.fullmatch(raw):
                raise RuntimeError(f"Unexpected sbatch --parsable response: {raw!r}; journal={self.path}")
            self.data["jobs"][raw] = {"name": job_name, "state": "SUBMITTED"}
            self.data["intent"] = None
            self._save()
        finally:
            self._critical = False
        self._check_signal()
        return raw

    def terminal(self, job_id: str, state: str):
        if job_id not in self.data["jobs"]:
            raise RuntimeError(f"Unowned Slurm job {job_id}")
        self.data["jobs"][job_id]["state"] = state
        self.data["jobs"][job_id]["terminal"] = True
        self._save()

    def outstanding(self) -> set[str]:
        return {job for job, info in self.data["jobs"].items() if not info.get("terminal")}

    def handoff(self, jobs: set[str]):
        if jobs != self.outstanding() or not jobs or self.data["intent"]:
            raise RuntimeError("Invalid Slurm dependency-chain handoff")
        self._handoff = set(jobs)

    def finish(self, return_code: int):
        self._check_signal()
        if return_code != 0:
            # __exit__ will clean up with further signals deferred.
            return
        if self.outstanding() != (self._handoff or set()) or self.data["intent"]:
            raise RuntimeError("SeqFeat cannot return success with unaccounted Slurm jobs")
        if self._submission_attempted:
            # A terminal accounting record may briefly precede removal from
            # squeue. Allow that normal controller lag before failing closed.
            deadline = time.monotonic() + 15
            while True:
                unexpected = _owned_in_queue(self.token) - (self._handoff or set())
                if not unexpected:
                    break
                if time.monotonic() >= deadline:
                    raise RuntimeError(f"Unexpected live SeqFeat jobs at parent exit: {sorted(unexpected)}")
                time.sleep(2)
        self.data["phase"] = "handoff" if self._handoff else "complete"
        if self._handoff:
            self.data["handoff_jobs"] = sorted(self._handoff)
        self._save()

    def _cleanup(self):
        # Preserve the initiating error. Even if storage is unavailable, use
        # the in-memory registry and exact-token lookup for cancellation.
        self.data["phase"] = "cleanup_pending"
        try:
            self._save()
        except Exception:
            log.exception("Could not persist cleanup start: %s", self.path)
        known = self.outstanding()
        if not self._submission_attempted and not self.data["intent"]:
            self.data["phase"] = "aborted"
            self._save()
            return
        try:
            live = _owned_in_queue(self.token) | known
        except Exception:
            log.exception("Cannot discover owned jobs; cancelling acknowledged outstanding IDs")
            live = known
        if live:
            log.warning("Cancelling SeqFeat-owned Slurm jobs: %s", ", ".join(sorted(live)))
            # Exact IDs, never a username/name/partition cancellation.
            try:
                subprocess.run(["scancel", *sorted(live)], check=True,
                               capture_output=True, text=True, timeout=15)
            except Exception:
                log.exception("scancel failed; inspect lifecycle journal %s", self.path)
        deadline = time.monotonic() + self.cleanup_seconds
        while True:
            try:
                remaining = _owned_in_queue(self.token)
                self.data["remaining_jobs"] = sorted(remaining)
                if not remaining and not self.data["intent"]:
                    self.data["phase"] = "aborted"
                    break
                if not remaining:
                    # Unknown acknowledgement remains a manual recovery gate.
                    break
            except Exception:
                log.warning("Cannot verify cancellation for %s", self.token, exc_info=True)
            if time.monotonic() >= deadline:
                break
            time.sleep(min(2, max(0, deadline - time.monotonic())))
        try:
            self._save()
        except Exception:
            log.exception("Could not persist cleanup outcome: %s", self.path)
        if self.data["phase"] != "aborted":
            log.error("SeqFeat cleanup unconfirmed; inspect %s before restarting", self.path)

    def __exit__(self, exc_type, exc, tb):
        self._critical = True
        try:
            if exc_type is not None or self.data["phase"] == "running":
                try:
                    self._cleanup()
                except BaseException:
                    log.exception("Lifecycle cleanup interrupted; journal=%s", self.path)
        finally:
            self._release()
        return False
