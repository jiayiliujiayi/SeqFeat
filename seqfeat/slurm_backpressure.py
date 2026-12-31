"""Bounded submission backpressure for explicitly rejected ordinary sbatch jobs."""
from __future__ import annotations

import os
import re
import subprocess
import time
from dataclasses import asdict, dataclass

# Deliberately narrow: confirmed on Amarel. Generic accounting-policy messages
# can mean permanently invalid resources, account, or partition.
_REASON = "QOSMaxSubmitJobPerUserLimit"


def is_qos_submit_rejection(exc: subprocess.CalledProcessError) -> bool:
    if exc.returncode <= 0 or (exc.stdout or "").strip():
        return False
    return bool(re.search(r"(?<!\w)" + _REASON + r"(?!\w)", str(exc.stderr or "")))


class SubmissionDeferred(RuntimeError):
    """The controller explicitly rejected the request; no job ID was returned."""


@dataclass(frozen=True)
class BackpressureSettings:
    max_wait_seconds: int = 1800
    initial_delay_seconds: int = 15
    max_delay_seconds: int = 120

    def __post_init__(self):
        if self.max_wait_seconds < 0 or not 1 <= self.initial_delay_seconds <= self.max_delay_seconds:
            raise ValueError("Invalid Slurm submission backpressure settings")

    @classmethod
    def from_env(cls) -> BackpressureSettings:
        values = []
        for key, default in (
            ("SEQFEAT_SLURM_SUBMIT_MAX_WAIT", 1800),
            ("SEQFEAT_SLURM_SUBMIT_INITIAL_DELAY", 15),
            ("SEQFEAT_SLURM_SUBMIT_MAX_DELAY", 120),
        ):
            raw = os.getenv(key, str(default))
            try:
                values.append(int(raw))
            except ValueError as exc:
                raise ValueError(f"{key} must be an integer in seconds; got {raw!r}") from exc
        return cls(*values)

    def as_dict(self) -> dict:
        return asdict(self)


class SubmissionBackpressure:
    """One global cooldown for consecutive explicitly rejected submissions.

    Progress (an accepted submission) resets the rejection episode. A rejected
    submission does not consume a feature chunk's execution retry budget.
    """

    def __init__(self, settings: BackpressureSettings):
        self.settings = settings
        self.started: float | None = None
        self.next_at = 0.0
        self.next_delay = settings.initial_delay_seconds

    def remaining_delay(self) -> float:
        if self.started is None:
            return 0.0
        return max(0.0, self.next_at - time.monotonic())

    def ready(self) -> bool:
        return self.remaining_delay() == 0

    def defer(self, error: SubmissionDeferred) -> float:
        now = time.monotonic()
        if self.started is None:
            self.started = now
        remaining = self.settings.max_wait_seconds - (now - self.started)
        if remaining <= 0:
            raise RuntimeError(
                f"Slurm submission backpressure exhausted after {now - self.started:.1f}s "
                f"(configured maximum {self.settings.max_wait_seconds}s): {error}"
            ) from error
        delay = min(float(self.next_delay), remaining)
        self.next_at = now + delay
        self.next_delay = min(self.next_delay * 2, self.settings.max_delay_seconds)
        return delay

    def accepted(self):
        self.started = None
        self.next_at = 0.0
        self.next_delay = self.settings.initial_delay_seconds
