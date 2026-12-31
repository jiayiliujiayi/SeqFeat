"""Conservative diagnosis of failed Slurm workers using bounded stderr reads."""
from __future__ import annotations

import os
import re
import stat
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable

TAIL_BYTES = 65536
_SHARED_ROOTS = (Path("/projectsp"), Path("/projects"), Path("/home"), Path("/scratch"))
_INFRA = {"PREEMPTED", "NODE_FAIL", "REVOKED", "BOOT_FAIL"}
# Match diagnostic lines, never source code or a path in an unrelated traceback frame.
_DIAG = re.compile(r"^(?:[\w.]+(?:Error|Exception)|Error|Exception|ERROR(?::[^:]+)?):", re.I)
_QUOTED_PATH = re.compile(r"['\"](/[^'\"]+)['\"]")
_SIGNAL = "[ERROR] SEQFEAT TRANSIENT SHARED FILESYSTEM "
_STRONG_FS = ("stale file handle", "transport endpoint is not connected", "remote i/o error")


@dataclass(frozen=True)
class FailureDiagnosis:
    classification: str
    evidence: str
    stderr_status: str
    waitable: bool = False


def stderr_wait_seconds() -> int:
    raw = os.getenv("SEQFEAT_SLURM_STDERR_WAIT", "30")
    try:
        value = int(raw)
    except ValueError as exc:
        raise ValueError("SEQFEAT_SLURM_STDERR_WAIT must be an integer (0–300 seconds)") from exc
    if not 0 <= value <= 300:
        raise ValueError("SEQFEAT_SLURM_STDERR_WAIT must be between 0 and 300 seconds")
    return value


def read_stderr_tail(path: Path | None) -> tuple[str, str]:
    if path is None:
        return "", "missing"
    try:
        with Path(path).open("rb") as fh:
            fh.seek(0, os.SEEK_END)
            size = fh.tell()
            fh.seek(max(0, size - TAIL_BYTES), os.SEEK_SET)
            text = fh.read(TAIL_BYTES).decode("utf-8", errors="replace")
        return (text, "visible") if text.strip() else ("", "empty")
    except FileNotFoundError:
        return "", "missing"
    except OSError:
        return "", "unreadable"


def _shared_path(path: Path, roots: Iterable[Path]) -> bool:
    if not path.is_absolute():
        return False
    # Include lexical and resolved paths to handle Amarel's /home symlinks.
    try:
        candidates = (path, path.resolve(strict=False))
        for base in (*_SHARED_ROOTS, *roots):
            base = Path(base).absolute()
            resolved = base.resolve(strict=False)
            if any(candidate.is_relative_to(root) for candidate in candidates for root in (base, resolved)):
                return True
    except (OSError, RuntimeError, ValueError):
        return False
    return False


def _visible_to_parent(raw: str, roots: Iterable[Path], kind: str = "any") -> bool:
    path = Path(raw)
    if not _shared_path(path, roots):
        return False
    try:
        info = path.stat()
        if kind == "dir":
            return stat.S_ISDIR(info.st_mode) and os.access(path, os.R_OK | os.X_OK)
        if kind in {"file", "exe"}:
            return (stat.S_ISREG(info.st_mode) and info.st_size > 0
                    and os.access(path, os.R_OK | (os.X_OK if kind == "exe" else 0)))
        return ((stat.S_ISREG(info.st_mode) and os.access(path, os.R_OK))
                or (stat.S_ISDIR(info.st_mode) and os.access(path, os.R_OK | os.X_OK)))
    except (OSError, ValueError):
        return False


def _asset_path(line: str) -> tuple[str, str] | None:
    # Deliberately require an exact asset path, not merely a populated bundle directory.
    patterns = (
        (r"Missing motif DB: (/.+?)\. Enable auto-download", "file"),
        (r"Resolved motif DB (?:missing/empty|does not exist): (/.+?) \(from [^)]*\)", "file"),
        (r"Missing DeepBind executable: (/.+)$", "exe"),
        (r"DeepBind db\.tsv not found: (/.+)$", "file"),
        (r"DeepBind params dir not found: (/.+)$", "dir"),
        (r"Missing required Sei asset: [^:]+: (/.+)$", "file"),
        (r"Sei (?:resources )?directory does not exist: (/.+)$", "dir"),
    )
    for pattern, kind in patterns:
        match = re.search(pattern, line)
        if match:
            return match.group(1).strip(), kind
    return None


def diagnose_failure(state: str, exit_code: str | None, stderr_path: Path | None,
                     *, shared_roots: Iterable[Path] = ()) -> FailureDiagnosis:
    state = str(state or "").upper().split("+", 1)[0].split(" ", 1)[0]
    code = str(exit_code or "")
    roots = tuple(shared_roots)
    # Authoritative scheduler resource/termination states take precedence over
    # stale or incidental stderr. Explicit EX_TEMPFAIL is handled for FAILED.
    if state in _INFRA:
        return FailureDiagnosis("transient_infrastructure", f"Slurm state={state}", "not_needed")
    if state in {"OUT_OF_MEMORY", "OOM", "OUT_OF_ME"} or code.startswith("0:125"):
        return FailureDiagnosis("resource_oom", f"Slurm state={state}; exit={code}", "not_needed")
    if state.startswith("TIMEOUT") or state == "DEADLINE":
        return FailureDiagnosis("resource_timeout", f"Slurm state={state}", "not_needed")
    if state == "CANCELLED":
        return FailureDiagnosis("cancelled", "Slurm cancelled job", "not_needed")
    if state != "FAILED":
        return FailureDiagnosis("unknown_failure", f"Slurm state={state}", "not_needed")
    if code.startswith("75:"):
        return FailureDiagnosis("transient_shared_filesystem", "Worker returned EX_TEMPFAIL (75)", "not_needed")

    text, visibility = read_stderr_tail(stderr_path)
    lines = text.splitlines()
    for line in reversed(lines):
        # The generated wrapper emits this marker on explicit preflight failures.
        if line.startswith(_SIGNAL):
            return FailureDiagnosis("transient_shared_filesystem", line[:500], visibility)
        if not _DIAG.match(line) and not line.startswith("Feature dependency check failed:"):
            continue
        lower = line.lower()
        # Strong OS evidence is sufficient even if no path is printed by the OS.
        if any(marker in lower for marker in _STRONG_FS):
            return FailureDiagnosis("transient_shared_filesystem", line[:500], visibility)
        paths = _QUOTED_PATH.findall(line)
        if "input/output error" in lower and any(_shared_path(Path(path), roots) for path in paths):
            return FailureDiagnosis("transient_shared_filesystem", line[:500], visibility)
        if "fileexistserror:" in lower and "[errno 17]" in lower:
            # exist_ok=True + a directory which the parent can see is the
            # anomalous pathlib pattern observed on Amarel. An existing
            # regular file or an ordinary mkdir collision is not retryable.
            if re.search(r"\.mkdir\([^\n]*exist_ok\s*=\s*True", text) and any(
                _visible_to_parent(path, roots, "dir") for path in paths
            ):
                return FailureDiagnosis("transient_shared_filesystem",
                    f"Idempotent mkdir failed although directory is visible to parent: {line[:400]}", visibility)
        if ("filenotfounderror:" in lower or "[errno 2]" in lower) and "no such file or directory" in lower:
            if any(_visible_to_parent(path, roots) for path in paths):
                return FailureDiagnosis("transient_shared_filesystem",
                    f"Missing path is visible to parent: {line[:400]}", visibility)
        asset = _asset_path(line)
        if asset and _visible_to_parent(asset[0], roots, asset[1]):
            return FailureDiagnosis("transient_shared_filesystem",
                f"Child reported missing asset visible to parent: {asset[0]}", visibility)

    # A traceback or warning may be visible before the final exception line.
    complete_lines = lines if text.endswith(("\n", "\r")) else lines[:-1]
    decisive = any(_DIAG.match(line) or line.startswith("Feature dependency check failed:") for line in complete_lines)
    return FailureDiagnosis("software_or_runtime_error",
        "No corroborated transient filesystem evidence" if decisive else f"stderr {visibility}; no complete diagnostic",
        visibility, waitable=not decisive)
