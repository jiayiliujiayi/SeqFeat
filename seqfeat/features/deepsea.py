from __future__ import annotations

import gzip
import json
import logging
import time
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import pandas as pd
import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

from .base import FeatureContext
from .sei_local import infer_local_sei

log = logging.getLogger("seqfeat.features.deepsea")

BASE_URL = "https://hb.flatironinstitute.org"
JOBS_ENDPOINT = "/api/deepsea/jobs/"
USER_AGENT = "seqfeat-deepsea/0.5"


def _is_gzip_file(path: Path) -> bool:
    try:
        if not path.exists() or path.stat().st_size < 2:
            return False
        with path.open("rb") as f:
            return f.read(2) == b"\x1f\x8b"
    except Exception:
        return False



def _peek_bytes(path: Path, n: int = 8192) -> bytes:
    try:
        with path.open("rb") as f:
            return f.read(n)
    except Exception:
        return b""



def _open_text_auto(path: Path):
    if _is_gzip_file(path):
        return gzip.open(path, "rt")
    return path.open("r", encoding="utf-8", errors="replace")



def _mk_session() -> requests.Session:
    s = requests.Session()
    s.headers.update({"User-Agent": USER_AGENT, "Accept": "*/*"})
    retry = Retry(
        total=8,
        connect=5,
        read=5,
        backoff_factor=1.5,
        status_forcelist=(429, 500, 502, 503, 504),
        allowed_methods=frozenset(["GET", "POST"]),
        raise_on_status=False,
    )
    s.mount("https://", HTTPAdapter(max_retries=retry))
    return s



def _normalize_s3_url(url: str) -> str:
    if url.startswith("http://s3-") or url.startswith("http://s3."):
        return "https://" + url[len("http://") :]
    return url



def _download_file(session: requests.Session, url: str, out_path: Path, timeout_s: int) -> None:
    url = _normalize_s3_url(url)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    tmp = out_path.with_suffix(out_path.suffix + ".part")
    with session.get(url, stream=True, timeout=timeout_s) as r:
        r.raise_for_status()
        with tmp.open("wb") as f:
            for chunk in r.iter_content(1 << 20):
                if chunk:
                    f.write(chunk)
            f.flush()
            try:
                import os
                os.fsync(f.fileno())
            except Exception:
                pass

    if tmp.exists():
        tmp.replace(out_path)
    elif out_path.exists():
        log.warning("deepsea: output already finalized by another process: %s", out_path)
    else:
        raise FileNotFoundError(
            f"deepsea: temporary download file missing before finalize: tmp={tmp} out={out_path}"
        )



def _save_json(path: Path, payload: dict) -> None:
    tmp = path.with_suffix(path.suffix + ".part")
    tmp.write_text(json.dumps(payload, indent=2))
    tmp.replace(path)



def _read_fasta_records(path: Path) -> List[Tuple[str, str]]:
    hdr: Optional[str] = None
    seq: List[str] = []
    out: List[Tuple[str, str]] = []
    with path.open("r", encoding="utf-8", errors="replace") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if hdr is not None:
                    out.append((hdr, "".join(seq)))
                hdr = line[1:].strip().split()[0]
                seq = []
            else:
                seq.append(line)
        if hdr is not None:
            out.append((hdr, "".join(seq)))
    return out



def _fasta_text(records: List[Tuple[str, str]]) -> str:
    return "\n".join(f">{h}\n{s}" for h, s in records)



def _chunk_records(records: List[Tuple[str, str]], chunk_size: int) -> List[List[Tuple[str, str]]]:
    if chunk_size <= 0:
        return [records]
    return [records[i : i + chunk_size] for i in range(0, len(records), chunk_size)]



def _detect_id_col(cols: List[str]) -> int:
    keys = [c.strip().lower() for c in cols]
    for cand in ["sequence_id", "sequence", "seqname", "seq_name", "name", "id", "header"]:
        if cand in keys:
            return keys.index(cand)
    return 0



def _read_tsv_ids(path: Path) -> List[str]:
    ids: List[str] = []
    with _open_text_auto(path) as fh:
        header = fh.readline()
        if not header:
            return ids
        cols = header.rstrip("\n").split("\t")
        id_col = _detect_id_col(cols)
        for line in fh:
            if not line.strip():
                continue
            fields = line.rstrip("\n").split("\t")
            if 0 <= id_col < len(fields):
                ids.append(fields[id_col])
    return ids



def _validate_ids_strict(fasta_ids: List[str], tsv_path: Path) -> Tuple[bool, str]:
    try:
        tsv_ids = _read_tsv_ids(tsv_path)
    except Exception as e:
        head = _peek_bytes(tsv_path, 200)
        return False, f"read_failed({type(e).__name__}): head={head!r}"
    if len(tsv_ids) != len(fasta_ids):
        return False, f"count_mismatch(fasta={len(fasta_ids)} tsv={len(tsv_ids)})"
    for i, (a, b) in enumerate(zip(fasta_ids, tsv_ids), start=1):
        if a != b:
            return False, f"id_mismatch_at_{i}(fasta={a} tsv={b})"
    return True, "ok"



def _tsv_looks_tabular(path: Path) -> bool:
    head = _peek_bytes(path, 16384)
    if not head:
        return False
    try:
        text = head.decode("utf-8", errors="replace")
    except Exception:
        return False
    lines = [ln for ln in text.splitlines() if ln.strip()]
    first = lines[0] if lines else text.strip()
    if not first:
        return False
    if "\t" in first:
        return True
    first_lower = first.lower()
    return any(tok in first_lower for tok in ["index", "name", "sequence", "sequence_id", "seqname", "header", "id"])



def _load_predictions(tsv_path: Path, fasta_ids: List[str]) -> pd.DataFrame:
    compression = "gzip" if _is_gzip_file(tsv_path) else None
    df = pd.read_csv(tsv_path, sep="\t", compression=compression)
    for c in list(df.columns):
        if c.strip().lower() == "index":
            df = df.drop(columns=[c])
            break
    df.insert(0, "seq_id", fasta_ids)
    lower = {c.lower(): c for c in df.columns}
    for cand in ["sequence_id", "sequence", "seqname", "seq_name", "name", "id", "header"]:
        if cand in lower:
            col = lower[cand]
            if col != "seq_id":
                df = df.drop(columns=[col])
    rename = {c: f"deepsea.{c}" for c in df.columns if c != "seq_id"}
    return df.rename(columns=rename)



def _submit_job(session: requests.Session, upload_text: str, title: str, model: str, assembly: str, timeout_s: int) -> str:
    url = BASE_URL + JOBS_ENDPOINT
    payload = {
        "ds_model": model,
        "input_type": "fasta",
        "title": title,
        "upload_textarea": upload_text,
        "genome_assembly": assembly,
    }
    r = session.post(url, json=payload, timeout=timeout_s)
    if not r.ok:
        raise RuntimeError(f"DeepSEA submit HTTP {r.status_code}: {r.text}")
    js = r.json()
    job_id = js.get("job_id")
    if not job_id:
        raise RuntimeError(f"DeepSEA submit missing job_id: {js}")
    return job_id



def _get_job(session: requests.Session, job_id: str, timeout_s: int = 60) -> dict:
    url = f"{BASE_URL}{JOBS_ENDPOINT}{job_id}/"
    r = session.get(url, timeout=timeout_s)
    if not r.ok:
        raise RuntimeError(f"DeepSEA status HTTP {r.status_code} for {job_id}: {r.text}")
    return r.json()



def _get_feature_url(job_json: dict) -> str:
    files = job_json.get("files") or {}
    feat = files.get("feature_predictions") or {}
    url = feat.get("url")
    if not url:
        raise RuntimeError(f"DeepSEA: completed but missing feature_predictions url. keys(files)={list(files.keys())}")
    return url


@dataclass
class _SubchunkJob:
    sub_idx: int
    sub_tag: str
    fasta_ids: List[str]
    records: List[Tuple[str, str]]
    state_path: Path
    out_path: Path
    job_id: Optional[str] = None
    retries: int = 0
    status: str = "pending"


@dataclass
class DeepSeaFeature:
    name: str = "deepsea"

    def check_deps(self, ctx: FeatureContext) -> None:
        backend = str(getattr(ctx.config, "deepsea_backend", "api") or "api").strip().lower()
        if backend == "api":
            try:
                import requests as _  # noqa: F401
            except Exception as e:
                raise RuntimeError("DeepSeaFeature(api) requires requests") from e
            return
        if backend == "sei_local":
            try:
                import torch as _  # noqa: F401
            except Exception as e:
                raise RuntimeError("DeepSeaFeature(sei_local) requires PyTorch") from e
            return
        raise RuntimeError(f"Unknown deepsea backend: {backend}")

    def compute(self, ctx: FeatureContext) -> pd.DataFrame:
        backend = str(getattr(ctx.config, "deepsea_backend", "api") or "api").strip().lower()
        if backend == "api":
            return self._compute_api(ctx)
        if backend == "sei_local":
            return self._compute_sei_local(ctx)
        raise RuntimeError(f"Unknown deepsea backend: {backend}")

    def _compute_sei_local(self, ctx: FeatureContext) -> pd.DataFrame:
        cfg = ctx.config
        fasta_path = Path(ctx.fasta1)
        input_tag = "input1"
        run_tag = cfg.prefix
        if ctx.extra:
            input_tag = ctx.extra.get("input_tag", "input1")
            run_tag = ctx.extra.get("deepsea_run_tag", cfg.prefix)

        root = Path(cfg.outdir) / ".out" / "deepsea" / cfg.prefix
        root.mkdir(parents=True, exist_ok=True)
        log.info(
            "deepsea: running local Sei backend for %s %s (batch_size=%s, require_len=%s)",
            run_tag,
            input_tag,
            getattr(cfg, "sei_batch_size", 128),
            getattr(cfg, "sei_require_len", 4096),
        )
        return infer_local_sei(cfg=cfg, fasta_path=fasta_path, input_tag=input_tag, root=root)

    def _compute_api(self, ctx: FeatureContext) -> pd.DataFrame:
        cfg = ctx.config
        fasta_path = Path(ctx.fasta1)
        records = _read_fasta_records(fasta_path)
        fasta_ids = [h for h, _ in records]
        if not fasta_ids:
            return pd.DataFrame({"seq_id": []})

        model = cfg.deepsea_model
        assembly = cfg.deepsea_assembly or (cfg.genome or "hg38")
        poll_every = int(cfg.deepsea_poll_every)
        submit_timeout = int(cfg.deepsea_submit_timeout)
        download_timeout = int(cfg.deepsea_download_timeout)
        resubmit_on_mismatch = bool(cfg.deepsea_resubmit_on_mismatch)
        max_retries = int(cfg.deepsea_max_retries)
        subchunk_size = max(1, int(getattr(cfg, "deepsea_chunk_size", 100) or 100))
        max_inflight = max(1, int(getattr(cfg, "deepsea_max_inflight", 2) or 2))
        submit_spacing = max(0, int(getattr(cfg, "deepsea_submit_spacing", 20) or 20))

        input_tag = "input1"
        run_tag = cfg.prefix
        if ctx.extra:
            input_tag = ctx.extra.get("input_tag", "input1")
            run_tag = ctx.extra.get("deepsea_run_tag", cfg.prefix)

        root = Path(cfg.outdir) / ".out" / "deepsea" / cfg.prefix
        root.mkdir(parents=True, exist_ok=True)

        subchunks = list(_chunk_records(records, subchunk_size))
        log.info(
            "deepsea(api): %s %s split into %d internal chunks (deepsea_chunk_size=%d, max_inflight=%d, submit_spacing=%ds)",
            run_tag,
            input_tag,
            len(subchunks),
            subchunk_size,
            max_inflight,
            submit_spacing,
        )

        jobs: List[_SubchunkJob] = []
        finished_parts: List[pd.DataFrame] = []
        for sub_idx, sub_records in enumerate(subchunks):
            sub_ids = [h for h, _ in sub_records]
            sub_tag = f"{input_tag}.sub_{sub_idx:04d}"
            state_path = root / f"{cfg.prefix}.{sub_tag}.deepsea_state.json"
            out_path = root / f"{cfg.prefix}.{sub_tag}.feature_predictions.tsv.gz"
            job = _SubchunkJob(
                sub_idx=sub_idx,
                sub_tag=sub_tag,
                fasta_ids=sub_ids,
                records=sub_records,
                state_path=state_path,
                out_path=out_path,
            )
            if out_path.exists():
                ok, reason = _validate_ids_strict(sub_ids, out_path)
                if ok:
                    log.info("deepsea(api): reuse cached predictions (%s)", out_path.name)
                    job.status = "completed"
                    finished_parts.append(_load_predictions(out_path, sub_ids))
                else:
                    log.warning("deepsea(api): cached predictions invalid for %s (%s); will resubmit", sub_tag, reason)
            if job.status != "completed" and state_path.exists():
                try:
                    st = json.loads(state_path.read_text())
                    job.job_id = st.get("job_id")
                    job.retries = int(st.get("retries", 0))
                    job.status = st.get("status", "pending")
                except Exception:
                    pass
            jobs.append(job)

        pending: List[_SubchunkJob] = [j for j in jobs if j.status != "completed"]
        inflight: Dict[int, _SubchunkJob] = {}
        last_submit_ts = 0.0
        restored = [j for j in pending if j.job_id]
        fresh = [j for j in pending if not j.job_id]
        for j in restored[:max_inflight]:
            inflight[j.sub_idx] = j
        pending = restored[max_inflight:] + fresh

        session = _mk_session()
        while pending or inflight:
            now = time.time()
            if pending and len(inflight) < max_inflight and (now - last_submit_ts) >= submit_spacing:
                job = pending.pop(0)
                if not job.job_id:
                    job.job_id = _submit_job(
                        session=session,
                        upload_text=_fasta_text(job.records),
                        title=f"SeqFeat {cfg.prefix} {job.sub_tag}",
                        model=str(model),
                        assembly=str(assembly),
                        timeout_s=submit_timeout,
                    )
                    job.status = "submitted"
                    _save_json(job.state_path, {
                        "job_id": job.job_id,
                        "status": job.status,
                        "retries": job.retries,
                        "sub_idx": job.sub_idx,
                        "sub_tag": job.sub_tag,
                    })
                    log.info("deepsea(api): submitted %s.%s -> job_id=%s", run_tag, job.sub_tag, job.job_id)
                    last_submit_ts = time.time()
                inflight[job.sub_idx] = job

            completed_now: List[int] = []
            for sub_idx, job in list(inflight.items()):
                js = _get_job(session, job.job_id)
                status = (js.get("status") or "").lower()
                if status == "completed":
                    url = _get_feature_url(js)
                    _download_file(session, url, job.out_path, timeout_s=download_timeout)
                    if not _is_gzip_file(job.out_path) and not _tsv_looks_tabular(job.out_path):
                        head = _peek_bytes(job.out_path, 400)
                        raise RuntimeError(
                            f"deepsea(api): {job.sub_tag} output is neither gzip nor recognizable TSV. First bytes: {head!r}"
                        )
                    ok, reason = _validate_ids_strict(job.fasta_ids, job.out_path)
                    if ok:
                        _save_json(job.state_path, {
                            "job_id": job.job_id,
                            "status": "completed",
                            "retries": job.retries,
                            "outfile": str(job.out_path),
                            "sub_idx": job.sub_idx,
                            "sub_tag": job.sub_tag,
                        })
                        log.info("deepsea(api): downloaded + validated %s", job.out_path.name)
                        finished_parts.append(_load_predictions(job.out_path, job.fasta_ids))
                        completed_now.append(sub_idx)
                    else:
                        log.warning("deepsea(api): ID mismatch for %s (%s)", job.sub_tag, reason)
                        if resubmit_on_mismatch and job.retries < max_retries:
                            job.retries += 1
                            job.job_id = None
                            job.status = f"mismatch:{reason}"
                            try:
                                job.out_path.unlink(missing_ok=True)
                            except Exception:
                                pass
                            _save_json(job.state_path, {
                                "job_id": None,
                                "status": job.status,
                                "retries": job.retries,
                                "sub_idx": job.sub_idx,
                                "sub_tag": job.sub_tag,
                            })
                            completed_now.append(sub_idx)
                            pending.append(job)
                        else:
                            head = _peek_bytes(job.out_path, 200)
                            raise RuntimeError(f"deepsea(api): mismatch for {run_tag}.{job.sub_tag}: {reason}. head={head!r}")
                elif status.startswith("error") or status == "failed":
                    raise RuntimeError(f"deepsea(api): job failed for {run_tag}.{job.sub_tag}: {js.get('status')}")
            for sub_idx in completed_now:
                inflight.pop(sub_idx, None)
            if pending or inflight:
                time.sleep(max(1, poll_every))

        merged = pd.concat(finished_parts, axis=0, ignore_index=True) if finished_parts else pd.DataFrame({"seq_id": fasta_ids})
        order_map = {sid: i for i, sid in enumerate(fasta_ids)}
        merged["_ord"] = merged["seq_id"].map(order_map)
        merged = merged.sort_values("_ord").drop(columns=["_ord"]).reset_index(drop=True)
        return merged
