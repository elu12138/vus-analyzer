"""HTTP client with a local SQLite cache, gentle rate limits and bounded retries."""

from __future__ import annotations

import logging
import os
import random
import threading
import time
from collections.abc import Callable
from pathlib import Path
from typing import Any
from urllib.parse import urlparse

import requests
from requests_cache import CachedSession
from tenacity import Retrying, retry_if_exception_type, stop_after_attempt

from vus_analyzer.errors import RetrievalError, TransientRetrievalError

logger = logging.getLogger(__name__)

RETRYABLE_STATUS = {408, 425, 429, 500, 502, 503, 504}


class CachedAPIClient:
    """Synchronous JSON/download client designed for public bioinformatics APIs.

    Successful GETs are persisted in SQLite via requests-cache.  Only transient
    failures are retried; 4xx responses other than 408/425/429 fail immediately
    with a short, actionable message.  A minimum interval is enforced per host.
    """

    def __init__(
        self,
        cache_dir: Path | str = Path("data/cache"),
        expire_days: int = 7,
        *,
        timeout: float = 40.0,
        max_attempts: int = 4,
        user_agent: str = "VUS-Analyzer-Prototype/0.2 (research use; low-rate)",
        min_interval_overrides: dict[str, float] | None = None,
        cache_enabled: bool = True,
    ) -> None:
        self.cache_dir = Path(cache_dir)
        self.cache_dir.mkdir(parents=True, exist_ok=True)
        self.timeout = float(timeout)
        self.max_attempts = max(1, int(max_attempts))
        self.user_agent = user_agent
        self._min_interval = {
            "eutils.ncbi.nlm.nih.gov": 0.42,  # ~2.4 requests/s, below the 3/s anonymous limit
            "rest.uniprot.org": 0.12,
            "myvariant.info": 0.22,
            "rest.ensembl.org": 0.08,
            "alphafold.ebi.ac.uk": 0.05,
            "www.ebi.ac.uk": 0.12,
            "files.rcsb.org": 0.12,
        }
        if min_interval_overrides:
            self._min_interval.update({k.lower(): v for k, v in min_interval_overrides.items()})
        self._last_call: dict[str, float] = {}
        self._host_locks: dict[str, threading.Lock] = {}
        self._lock = threading.Lock()
        self.cache_enabled = cache_enabled
        if cache_enabled:
            self.session: requests.Session = CachedSession(
                cache_name=str(self.cache_dir / "api_cache"),
                backend="sqlite",
                expire_after=expire_days * 86400,
                allowable_codes=(200,),
                stale_if_error=True,
            )
        else:
            self.session = requests.Session()
        self.session.headers.update(
            {
                "User-Agent": self.user_agent,
                "Accept": "application/json, text/plain, */*",
            }
        )

    def _lock_for(self, host: str) -> threading.Lock:
        with self._lock:
            return self._host_locks.setdefault(host, threading.Lock())

    def _pace(self, host: str) -> None:
        delay = self._min_interval.get(host, 0.1)
        lock = self._lock_for(host)
        with lock:
            elapsed = time.monotonic() - self._last_call.get(host, -1e9)
            remaining = delay - elapsed
            if remaining > 0:
                time.sleep(remaining)
            self._last_call[host] = time.monotonic()

    @staticmethod
    def _retry_after(response: requests.Response) -> float | None:
        raw = response.headers.get("Retry-After")
        if not raw:
            return None
        try:
            return max(0.0, float(raw))
        except ValueError:
            return None

    def _get_once(
        self, url: str, params: dict[str, Any] | None, timeout: float, headers: dict[str, str] | None
    ) -> requests.Response:
        host = (urlparse(url).hostname or "").lower()
        self._pace(host)
        try:
            response = self.session.get(
                url, params=params, timeout=timeout, headers=headers or {}, allow_redirects=True
            )
        except (requests.Timeout, requests.ConnectionError) as exc:
            raise TransientRetrievalError(f"{host} 暂时不可达：{type(exc).__name__}") from exc
        except requests.RequestException as exc:
            raise RetrievalError(f"{host} 请求失败：{exc}") from exc

        status = int(response.status_code)
        if status == 200:
            return response
        snippet = (response.text or "")[:240].replace("\n", " ").strip()
        if status in RETRYABLE_STATUS:
            retry_after = self._retry_after(response)
            response.close()
            err = TransientRetrievalError(
                f"{host} 暂时返回 HTTP {status}（已限速/退避重试）：{snippet or '无响应正文'}"
            )
            err.retry_after = retry_after  # type: ignore[attr-defined]
            raise err
        response.close()
        if status == 404:
            raise RetrievalError(f"{host} 未找到请求的资源（HTTP 404）：{snippet or url}")
        raise RetrievalError(f"{host} 返回 HTTP {status}：{snippet or '无响应正文'}")

    def _retry_delay(self, retry_state: Any) -> float:
        exc = retry_state.outcome.exception() if retry_state.outcome else None
        attempt = int(getattr(retry_state, "attempt_number", 1))
        retry_after = getattr(exc, "retry_after", None)
        # Exponential backoff with jitter, capped at 12 s.  Respect Retry-After if larger.
        backoff = min(12.0, 0.7 * (2 ** max(0, attempt - 1))) * (0.75 + random.random() * 0.5)
        delay = max(backoff, float(retry_after or 0.0))
        logger.warning("上游暂时失败（第 %d 次），%.1fs 后重试：%s", attempt, delay, exc)
        # tenacity performs the sleep using the returned duration.  Sleeping here
        # *and* returning None caused a TypeError on the first real retry.
        return min(delay, 30.0)

    def _request(
        self,
        url: str,
        *,
        params: dict[str, Any] | None = None,
        timeout: float | None = None,
        headers: dict[str, str] | None = None,
    ) -> requests.Response:
        effective_params = dict(params or {})
        host = (urlparse(url).hostname or "").lower()
        if host == "eutils.ncbi.nlm.nih.gov":
            effective_params.setdefault("tool", "vus-analyzer")
            if api_key := os.environ.get("NCBI_API_KEY"):
                effective_params.setdefault("api_key", api_key)
                self._min_interval[host] = 0.105
        retrying = Retrying(
            stop=stop_after_attempt(self.max_attempts),
            retry=retry_if_exception_type(TransientRetrievalError),
            wait=self._retry_delay,
            reraise=True,
        )
        for attempt in retrying:
            with attempt:
                return self._get_once(url, effective_params, timeout or self.timeout, headers)
        raise AssertionError("unreachable")

    def get_json(
        self,
        url: str,
        params: dict[str, Any] | None = None,
        timeout: float | None = None,
        headers: dict[str, str] | None = None,
    ) -> Any:
        response = self._request(url, params=params, timeout=timeout, headers=headers)
        try:
            return response.json()
        except ValueError as exc:
            preview = (response.text or "")[:200].replace("\n", " ")
            raise RetrievalError(f"上游返回的不是有效 JSON：{preview}") from exc

    def download_file(
        self, url: str, dest: Path | str, *, timeout: float = 180.0, min_bytes: int = 1
    ) -> Path:
        """Download a URL atomically; reuse a non-empty existing file.

        Content is cached in the same session.  Writes go to a sibling temporary
        file and are replaced atomically so an interrupted download cannot be
        mistaken for a valid model on the next run.
        """
        target = Path(dest)
        if target.is_file() and target.stat().st_size >= min_bytes:
            return target
        target.parent.mkdir(parents=True, exist_ok=True)
        response = self._request(url, timeout=timeout)
        content = response.content
        if len(content) < min_bytes:
            raise RetrievalError(f"下载内容过短（{len(content)} bytes），预期至少 {min_bytes}: {url}")
        # Keep the atomic temp name short: very long pytest/project paths can exceed
        # Windows' legacy MAX_PATH when the destination filename is long.
        temp = target.parent / f".download-{os.getpid()}-{threading.get_ident()}.part"
        try:
            temp.write_bytes(content)
            os.replace(temp, target)
        finally:
            if temp.exists():
                temp.unlink(missing_ok=True)
        return target
