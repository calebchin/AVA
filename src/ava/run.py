"""Async orchestrator, Turn-0 pileup pre-extractor, and telemetry for AVA."""

from __future__ import annotations

import argparse
import asyncio
import contextlib
import csv
import hashlib
import importlib.metadata
import io
import json
import math
import subprocess
import sys
import tempfile
import threading
import time
from collections.abc import Callable, Mapping, Sequence
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
from datetime import UTC, datetime
from pathlib import Path
from types import TracebackType
from typing import Any, Self

import pysam

from ava.bam import open_normal, open_tumor
from ava.evaluate import load_prediction
from ava.llm import LLMClient, LLMConfig, json_schema_response_format
from ava.pileup import build_variant_report

type ToolHandler = Callable[
    [Variant, dict[str, Any], pysam.AlignmentFile, pysam.AlignmentFile],
    dict[str, Any],
]

_REQUIRED_VARIANT_COLUMNS = frozenset({"variant_id", "chrom", "pos", "ref", "alt"})
_VERDICT_KEYS = frozenset(
    {
        "variant_id",
        "verdict",
        "p_real",
        "confidence",
        "decisive_features",
        "justification",
        "key_features",
    }
)
_KEY_FEATURE_KEYS = frozenset({"name", "value"})
_VALID_VERDICTS = frozenset({"real", "artifact"})
_VALID_CONFIDENCES = frozenset({"low", "medium", "high"})

_MANIFEST_FIELDS = (
    "variant_id",
    "status",
    "verdict",
    "p_real",
    "confidence",
    "turns",
    "tool_calls",
    "prompt_tokens",
    "cached_prompt_tokens",
    "completion_tokens",
    "reasoning_tokens",
    "wall_time_s",
    "error",
)

DEFAULT_SYSTEM_PROMPT = """\
You are a genomics variant-adjudication specialist. Review the matched tumor and \
normal read-level pileup evidence for a single candidate somatic single-nucleotide \
variant (SNV) and decide whether it is a REAL somatic SNV or a TECHNICAL ARTIFACT \
(sequencing/mapping error, or germline/shared signal).

HARD CONSTRAINTS
- Decide SOLELY from the read-level evidence provided (and any read-only inspection \
tools available in this session).
- Do not assume or invent caller annotations, FILTER flags, truth labels, or external \
database entries.

HOW TO JUDGE
- Points toward REAL somatic: alt supported on both strands; solid alt base \
qualities; solid mapping qualities; alt base spread across read positions (not \
clustered near read ends); low mismatch (NM) and soft-clip burden on alt reads; alt \
reads from many distinct fragment starts; alt allele absent in the matched normal.
- Points toward ARTIFACT: strong strand bias; low alt base quality; low/zero mapping \
quality; alt base clustered near read ends; high mismatch or soft-clip burden; alt \
support from few distinct fragments (duplicate stack); alt allele present in normal.
- Integrate the whole picture. At very low alt-read counts, absence of visible \
artifact signatures is not positive evidence of a real variant; reflect uncertainty \
in p_real and confidence.

OUTPUT
- Be decisive: choose "real" or "artifact" even under uncertainty.
- Return ONLY a JSON object matching the required verdict schema with fields: \
variant_id, verdict ("real"|"artifact"), p_real (float in [0, 1]), confidence \
("low"|"medium"|"high"), decisive_features (list of up to 5 short strings citing \
specific numbers), justification (concise IGV-style rationale), and key_features \
(list of {"name": string, "value": number|string|boolean|null} pairs).\
"""

VERDICT_JSON_SCHEMA: dict[str, Any] = {
    "type": "object",
    "additionalProperties": False,
    "required": [
        "variant_id",
        "verdict",
        "p_real",
        "confidence",
        "decisive_features",
        "justification",
        "key_features",
    ],
    "properties": {
        "variant_id": {"type": "string", "minLength": 1},
        "verdict": {"type": "string", "enum": ["real", "artifact"]},
        "p_real": {"type": "number", "minimum": 0.0, "maximum": 1.0},
        "confidence": {"type": "string", "enum": ["low", "medium", "high"]},
        "decisive_features": {
            "type": "array",
            "items": {"type": "string"},
            "maxItems": 5,
        },
        "justification": {"type": "string", "minLength": 1},
        "key_features": {
            "type": "array",
            "items": {
                "type": "object",
                "additionalProperties": False,
                "required": ["name", "value"],
                "properties": {
                    "name": {"type": "string", "minLength": 1},
                    "value": {
                        "type": ["number", "string", "boolean", "null"],
                    },
                },
            },
        },
    },
}


@dataclass(frozen=True, slots=True)
class Variant:
    """Single blinded candidate variant locus loaded from an input CSV."""

    variant_id: str
    chrom: str
    pos: int
    ref: str
    alt: str

    def __post_init__(self) -> None:
        """Validate `variant_id`, locus strings, and positive 1-based `pos`."""
        vid = self.variant_id
        if (
            not vid
            or vid in (".", "..")
            or "/" in vid
            or "\\" in vid
            or "\x00" in vid
            or Path(vid).name != vid
        ):
            raise ValueError(f"Invalid variant_id: {vid!r}")
        if not self.chrom.strip() or not self.ref.strip() or not self.alt.strip():
            raise ValueError(f"Empty chrom, ref, or alt for {vid!r}")
        if isinstance(self.pos, bool) or self.pos < 1:
            raise ValueError(f"pos must be >= 1 for {vid!r}, got {self.pos!r}")


@dataclass(frozen=True, slots=True)
class ToolSpec:
    """Read-only genomic inspection tool definition and synchronous BAM handler."""

    name: str
    schema: dict[str, Any]
    handler: ToolHandler

    def __post_init__(self) -> None:
        """Validate `name` and OpenAI function-tool `schema` consistency."""
        if not self.name or self.name != self.name.strip():
            raise ValueError(
                f"ToolSpec name must be non-empty without surrounding whitespace, "
                f"got {self.name!r}"
            )
        if self.schema.get("type") != "function":
            raise ValueError(f"ToolSpec {self.name!r} schema must have type='function'")
        fn = self.schema.get("function")
        if not isinstance(fn, dict) or fn.get("name") != self.name:
            raise ValueError(
                f"ToolSpec {self.name!r} schema['function']['name'] must match name"
            )


@dataclass(frozen=True, slots=True)
class RunConfig:
    """Orchestration, BAM pool, adjudication loop, and output settings for a run.

    `max_turns` caps investigation/adjudication turns; `max_schema_retries` allows
    that many additional corrective turns if final verdict JSON validation fails.
    """

    llm: LLMConfig
    variants_csv: Path
    out_dir: Path
    tumor_bam: str | Path | None = None
    tumor_bai: str | Path | None = None
    normal_bam: str | Path | None = None
    normal_bai: str | Path | None = None
    genome: str = "GRCh38"
    concurrency: int = 8
    bam_workers: int = 4
    max_turns: int = 6
    max_schema_retries: int = 2
    variant_timeout_s: float | None = None
    use_response_format: bool = True
    system_prompt: str = DEFAULT_SYSTEM_PROMPT
    resume: bool = True

    def __post_init__(self) -> None:
        """Validate concurrency, turn, retry, timeout, and prompt settings."""
        if self.concurrency < 1:
            raise ValueError(f"concurrency must be >= 1, got {self.concurrency}")
        if self.bam_workers < 1:
            raise ValueError(f"bam_workers must be >= 1, got {self.bam_workers}")
        if self.max_turns < 1:
            raise ValueError(f"max_turns must be >= 1, got {self.max_turns}")
        if self.max_schema_retries < 0:
            raise ValueError(
                f"max_schema_retries must be >= 0, got {self.max_schema_retries}"
            )
        if self.variant_timeout_s is not None and (
            not math.isfinite(self.variant_timeout_s) or self.variant_timeout_s <= 0
        ):
            raise ValueError(
                "variant_timeout_s must be finite and > 0, "
                f"got {self.variant_timeout_s}"
            )
        if not self.system_prompt.strip():
            raise ValueError("system_prompt must be non-empty")


@dataclass(frozen=True, slots=True)
class VariantResult:
    """Per-variant outcome and telemetry summary written to `run_manifest.csv`."""

    variant_id: str
    status: str
    verdict: str | None
    p_real: float | None
    confidence: str | None
    turns: int
    tool_calls: int
    prompt_tokens: int
    cached_prompt_tokens: int
    completion_tokens: int
    reasoning_tokens: int
    wall_time_s: float
    error: str | None = None


class BamPool:
    """Bounded worker pool keeping one reusable tumor/normal BAM pair per thread."""

    def __init__(
        self,
        *,
        max_workers: int,
        tumor_bam: str | Path | None = None,
        tumor_bai: str | Path | None = None,
        normal_bam: str | Path | None = None,
        normal_bai: str | Path | None = None,
    ) -> None:
        """Initialize the thread pool and BAM path settings."""
        self._tumor_bam = tumor_bam
        self._tumor_bai = tumor_bai
        self._normal_bam = normal_bam
        self._normal_bai = normal_bai
        self._executor = ThreadPoolExecutor(max_workers=max_workers)
        self._local = threading.local()
        self._lock = threading.Lock()
        self._handles: list[pysam.AlignmentFile] = []
        self._closed = False

    def __enter__(self) -> Self:
        """Enter the context manager and return the pool."""
        return self

    def __exit__(
        self,
        exc_type: type[BaseException] | None,
        exc: BaseException | None,
        tb: TracebackType | None,
    ) -> None:
        """Shut down the worker pool and close all open BAM handles."""
        self.close()

    def close(self) -> None:
        """Shut down the executor and close every thread-local BAM handle."""
        with self._lock:
            if self._closed:
                return
            self._closed = True
        self._executor.shutdown(wait=True)
        with self._lock:
            handles = list(self._handles)
            self._handles.clear()
        first_error: Exception | None = None
        for handle in handles:
            try:
                handle.close()
            except Exception as exc:
                if first_error is None:
                    first_error = exc
        if first_error is not None:
            raise first_error

    def _get_handles(self) -> tuple[pysam.AlignmentFile, pysam.AlignmentFile]:
        """Return the current thread's `(tumor, normal)` BAM handles, opening lazily."""
        cached: tuple[pysam.AlignmentFile, pysam.AlignmentFile] | None = getattr(
            self._local, "handles", None
        )
        if cached is not None:
            return cached
        with self._lock:
            if self._closed:
                raise RuntimeError("BAM pool is closed")
        tumor = open_tumor(self._tumor_bam, self._tumor_bai)
        try:
            normal = open_normal(self._normal_bam, self._normal_bai)
        except Exception:
            tumor.close()
            raise
        with self._lock:
            if self._closed:
                tumor.close()
                normal.close()
                raise RuntimeError("BAM pool is closed")
            self._handles.extend((tumor, normal))
        self._local.handles = (tumor, normal)
        return tumor, normal

    def _evict_handles(self) -> None:
        """Close and drop the current thread's cached BAM handles."""
        cached: tuple[pysam.AlignmentFile, pysam.AlignmentFile] | None = getattr(
            self._local, "handles", None
        )
        self._local.handles = None
        if cached is None:
            return
        with self._lock:
            for handle in cached:
                if handle in self._handles:
                    self._handles.remove(handle)
        for handle in cached:
            with contextlib.suppress(Exception):
                handle.close()

    async def validate(self) -> None:
        """Verify tumor and normal BAMs open on a worker thread, raising on failure."""
        loop = asyncio.get_running_loop()
        await loop.run_in_executor(self._executor, self._get_handles)

    def _extract_sync(self, variant: Variant, genome: str | None) -> dict[str, Any]:
        """Return the tumor and normal pileup report for `variant` on this thread."""
        bt, bn = self._get_handles()
        try:
            return build_variant_report(
                bt,
                bn,
                variant.chrom,
                variant.pos,
                variant.ref,
                variant.alt,
                variant_id=variant.variant_id,
                genome=genome,
            )
        except OSError:
            self._evict_handles()
            raise

    def _run_tool_sync(
        self,
        tool: ToolSpec,
        variant: Variant,
        arguments: dict[str, Any],
    ) -> dict[str, Any]:
        """Return `tool.handler` output for `variant` and `arguments` on this thread."""
        bt, bn = self._get_handles()
        try:
            return tool.handler(variant, arguments, bt, bn)
        except OSError:
            self._evict_handles()
            raise

    async def extract_evidence(
        self,
        variant: Variant,
        *,
        genome: str | None = None,
    ) -> dict[str, Any]:
        """Return the Turn-0 tumor/normal pileup report for `variant`."""
        loop = asyncio.get_running_loop()
        return await loop.run_in_executor(
            self._executor, self._extract_sync, variant, genome
        )

    async def run_tool(
        self,
        tool: ToolSpec,
        variant: Variant,
        arguments: dict[str, Any],
    ) -> dict[str, Any]:
        """Execute `tool` on a worker thread for `variant` and return its payload."""
        loop = asyncio.get_running_loop()
        return await loop.run_in_executor(
            self._executor, self._run_tool_sync, tool, variant, arguments
        )


def _index_tools(tools: Sequence[ToolSpec]) -> dict[str, ToolSpec]:
    """Return a `{name: ToolSpec}` mapping for `tools`, rejecting duplicate names."""
    tool_map: dict[str, ToolSpec] = {}
    for tool in tools:
        if tool.name in tool_map:
            raise ValueError(f"Duplicate tool name: {tool.name!r}")
        tool_map[tool.name] = tool
    return tool_map


def _write_text_atomic(path: Path, text: str) -> None:
    """Write UTF-8 `text` to `path` via a unique temporary file and atomic replace."""
    tmp_path: Path | None = None
    try:
        with tempfile.NamedTemporaryFile(
            mode="w",
            encoding="utf-8",
            dir=path.parent,
            prefix=f".{path.name}.",
            suffix=".tmp",
            delete=False,
        ) as fh:
            tmp_path = Path(fh.name)
            fh.write(text)
        tmp_path.replace(path)
    except BaseException:
        if tmp_path is not None:
            tmp_path.unlink(missing_ok=True)
        raise


def _write_json_atomic(path: Path, data: Any) -> None:
    """Write `data` as formatted JSON to `path` via an atomic same-directory replace."""
    _write_text_atomic(path, json.dumps(data, indent=2, allow_nan=False) + "\n")


def _sha256_text(text: str) -> str:
    """Return the lowercase hexadecimal SHA-256 digest of UTF-8 encoded `text`."""
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def _read_git_info() -> tuple[str | None, bool | None]:
    """Return `(git_sha, is_dirty)` for the AVA repository, or `(None, None)`."""
    repo_dir = Path(__file__).resolve().parent
    try:
        sha_proc = subprocess.run(
            ["git", "rev-parse", "HEAD"],
            cwd=repo_dir,
            capture_output=True,
            text=True,
            check=False,
            timeout=5,
        )
        if sha_proc.returncode != 0:
            return None, None
        sha = sha_proc.stdout.strip() or None
        status_proc = subprocess.run(
            ["git", "status", "--porcelain"],
            cwd=repo_dir,
            capture_output=True,
            text=True,
            check=False,
            timeout=5,
        )
        dirty = (
            bool(status_proc.stdout.strip()) if status_proc.returncode == 0 else None
        )
        return sha, dirty
    except (OSError, subprocess.SubprocessError):
        return None, None


def _resumable_prediction(
    runs_dir: Path, variant_id: str
) -> tuple[str, float, str] | None:
    """Return `(verdict, p_real, confidence)` if `variant_id` has a complete result."""
    verdict, p_real, confidence = load_prediction(runs_dir, variant_id)
    if verdict is not None and p_real is not None and confidence is not None:
        return verdict, p_real, confidence
    return None


def _read_prior_terminal_stats(
    trace_path: Path,
) -> tuple[int, int, int, int, int, int, float]:
    """Return `(turns, tool_calls, prompt, cached, completion, reasoning, wall_s)`.

    Read the last `"ok"` terminal event from `trace_path`, defaulting to zeros.
    """
    if not trace_path.is_file():
        return 0, 0, 0, 0, 0, 0, 0.0
    last_ok: dict[str, Any] | None = None
    try:
        with trace_path.open(encoding="utf-8") as fh:
            for line in fh:
                stripped = line.strip()
                if not stripped:
                    continue
                try:
                    record = json.loads(stripped)
                except json.JSONDecodeError:
                    continue
                if (
                    isinstance(record, dict)
                    and record.get("event") == "terminal"
                    and record.get("status") == "ok"
                ):
                    last_ok = record
    except OSError:
        return 0, 0, 0, 0, 0, 0, 0.0

    if last_ok is None:
        return 0, 0, 0, 0, 0, 0, 0.0

    def _int_field(key: str) -> int:
        val = last_ok.get(key)
        return val if isinstance(val, int) and not isinstance(val, bool) else 0

    raw_wall = last_ok.get("wall_time_s")
    wall_s = (
        float(raw_wall)
        if isinstance(raw_wall, (int, float))
        and not isinstance(raw_wall, bool)
        and math.isfinite(float(raw_wall))
        else 0.0
    )
    return (
        _int_field("turns"),
        _int_field("tool_calls"),
        _int_field("prompt_tokens"),
        _int_field("cached_prompt_tokens"),
        _int_field("completion_tokens"),
        _int_field("reasoning_tokens"),
        wall_s,
    )


def load_variants(csv_path: Path) -> list[Variant]:
    """Read `csv_path`, validate required locus columns, and return `Variant` rows."""
    with csv_path.open(newline="", encoding="utf-8") as fh:
        reader = csv.DictReader(fh)
        fieldnames = set(reader.fieldnames or ())
        missing = sorted(_REQUIRED_VARIANT_COLUMNS - fieldnames)
        if missing:
            raise ValueError(f"{csv_path} is missing required columns: {missing}")

        variants: list[Variant] = []
        seen_ids: set[str] = set()
        for row in reader:
            cleaned: dict[str, str] = {}
            for k, v in row.items():
                if k is None or v is None:
                    raise ValueError(
                        f"{csv_path}:{reader.line_num} has a different number of "
                        "columns than the header"
                    )
                cleaned[k] = v.strip()

            vid = cleaned["variant_id"]
            if (
                not vid
                or vid in (".", "..")
                or "/" in vid
                or "\\" in vid
                or "\x00" in vid
                or Path(vid).name != vid
            ):
                raise ValueError(f"Invalid variant_id: {vid!r}")
            if vid in seen_ids:
                raise ValueError(f"Duplicate variant_id {vid!r} in {csv_path}")
            seen_ids.add(vid)

            chrom = cleaned["chrom"]
            ref = cleaned["ref"].upper()
            alt = cleaned["alt"].upper()
            if not chrom or not ref or not alt:
                raise ValueError(
                    f"{csv_path}:{reader.line_num} has empty chrom, ref, or alt "
                    f"for {vid!r}"
                )
            try:
                pos = int(cleaned["pos"])
            except ValueError as exc:
                raise ValueError(
                    f"{csv_path}:{reader.line_num} has non-integer pos "
                    f"{cleaned['pos']!r} for {vid!r}"
                ) from exc
            if pos < 1:
                raise ValueError(
                    f"{csv_path}:{reader.line_num} has pos < 1 ({pos}) for {vid!r}"
                )

            variants.append(
                Variant(
                    variant_id=vid,
                    chrom=chrom,
                    pos=pos,
                    ref=ref,
                    alt=alt,
                )
            )
    return variants


def parse_verdict(raw_content: str, expected_variant_id: str) -> dict[str, Any]:
    """Return a validated verdict dict parsed from `raw_content` for a variant ID."""
    text = raw_content.strip()
    if text.startswith("```"):
        lines = text.splitlines()
        if len(lines) >= 2 and lines[-1].strip() == "```":
            text = "\n".join(lines[1:-1]).strip()

    try:
        data = json.loads(text)
    except json.JSONDecodeError as exc:
        raise ValueError(f"Invalid JSON: {exc.msg}") from exc
    if not isinstance(data, dict):
        raise ValueError("Verdict must be a JSON object")

    missing = sorted(_VERDICT_KEYS - data.keys())
    if missing:
        raise ValueError(f"Missing required verdict fields: {missing}")
    extra = sorted(data.keys() - _VERDICT_KEYS)
    if extra:
        raise ValueError(f"Unexpected verdict fields: {extra}")

    raw_vid = data["variant_id"]
    if not isinstance(raw_vid, str) or raw_vid.strip() != expected_variant_id:
        raise ValueError(
            f"variant_id mismatch: expected {expected_variant_id!r}, got {raw_vid!r}"
        )

    raw_verdict = data["verdict"]
    if not isinstance(raw_verdict, str):
        raise ValueError("verdict must be a string")
    verdict = raw_verdict.strip().lower()
    if verdict not in _VALID_VERDICTS:
        raise ValueError(f"verdict must be 'real' or 'artifact', got {raw_verdict!r}")

    raw_p = data["p_real"]
    if isinstance(raw_p, bool) or not isinstance(raw_p, (int, float)):
        raise ValueError(f"p_real must be a number in [0, 1], got {raw_p!r}")
    p_real = float(raw_p)
    if not math.isfinite(p_real) or not 0.0 <= p_real <= 1.0:
        raise ValueError(f"p_real must be finite and in [0, 1], got {raw_p!r}")

    raw_conf = data["confidence"]
    if not isinstance(raw_conf, str):
        raise ValueError("confidence must be a string")
    confidence = raw_conf.strip().lower()
    if confidence not in _VALID_CONFIDENCES:
        raise ValueError(
            f"confidence must be 'low', 'medium', or 'high', got {raw_conf!r}"
        )

    raw_decisive = data["decisive_features"]
    if (
        not isinstance(raw_decisive, list)
        or len(raw_decisive) > 5
        or not all(isinstance(item, str) and item.strip() for item in raw_decisive)
    ):
        raise ValueError(
            "decisive_features must be a list of at most 5 non-empty strings"
        )

    raw_just = data["justification"]
    if not isinstance(raw_just, str) or not raw_just.strip():
        raise ValueError("justification must be a non-empty string")

    raw_features = data["key_features"]
    if not isinstance(raw_features, list):
        raise ValueError("key_features must be a list of {name, value} objects")
    normalized_features: list[dict[str, Any]] = []
    for item in raw_features:
        if not isinstance(item, dict) or set(item.keys()) != _KEY_FEATURE_KEYS:
            raise ValueError(
                "Each key_features entry must be an object with keys 'name' and 'value'"
            )
        fname = item["name"]
        fval = item["value"]
        if not isinstance(fname, str) or not fname.strip():
            raise ValueError("Each key_features entry must have a non-empty name")
        if fval is not None and not isinstance(fval, (bool, int, float, str)):
            raise ValueError(
                f"key_features[{fname!r}] value must be a primitive or null"
            )
        if isinstance(fval, float) and not math.isfinite(fval):
            raise ValueError(f"key_features[{fname!r}] value must be finite")
        normalized_features.append({"name": fname.strip(), "value": fval})

    return {
        "variant_id": expected_variant_id,
        "verdict": verdict,
        "p_real": p_real,
        "confidence": confidence,
        "decisive_features": [s.strip() for s in raw_decisive],
        "justification": raw_just.strip(),
        "key_features": normalized_features,
    }


def build_initial_messages(
    variant: Variant,
    evidence: Mapping[str, Any],
    *,
    system_prompt: str,
    genome: str,
) -> list[dict[str, Any]]:
    """Return the initial system and user messages carrying Turn-0 `evidence`."""
    evidence_json = json.dumps(evidence, separators=(",", ":"), allow_nan=False)
    user_content = (
        f"CANDIDATE VARIANT\n"
        f"  variant_id : {variant.variant_id}\n"
        f"  locus      : {variant.chrom}:{variant.pos} ({genome}, 1-based)\n"
        f"  change     : {variant.ref} > {variant.alt}\n\n"
        f"TURN-0 PILEUP EVIDENCE (JSON)\n"
        f"{evidence_json}\n\n"
        "Adjudicate this candidate variant and return ONLY the verdict JSON object."
    )
    return [
        {"role": "system", "content": system_prompt},
        {"role": "user", "content": user_content},
    ]


def _append_trace(
    trace_path: Path,
    event: str,
    payload: Mapping[str, Any],
) -> None:
    """Append one timestamped JSON event line for `event` to `trace_path`."""
    record = {"ts": datetime.now(UTC).isoformat(), "event": event, **payload}
    with trace_path.open("a", encoding="utf-8") as fh:
        fh.write(json.dumps(record, allow_nan=False) + "\n")


def _write_run_metadata(
    config: RunConfig,
    tools: Sequence[ToolSpec],
    variant_count: int,
) -> Path:
    """Write or update `run_metadata.json` in `config.out_dir` and return its path."""
    try:
        ava_version = importlib.metadata.version("ava")
    except importlib.metadata.PackageNotFoundError:
        ava_version = "unknown"

    git_sha, git_dirty = _read_git_info()
    schema_canonical = json.dumps(VERDICT_JSON_SCHEMA, sort_keys=True)
    tools_canonical = json.dumps([t.schema for t in tools], sort_keys=True)

    snapshot: dict[str, Any] = {
        "started_at_utc": datetime.now(UTC).isoformat(),
        "ava_version": ava_version,
        "git_sha": git_sha,
        "git_dirty": git_dirty,
        "llm": {
            "base_url": config.llm.base_url,
            "model": config.llm.model,
            "temperature": config.llm.temperature,
            "seed": config.llm.seed,
            "max_tokens": config.llm.max_tokens,
            "connect_timeout_s": config.llm.connect_timeout_s,
            "read_timeout_s": config.llm.read_timeout_s,
            "max_retries": config.llm.max_retries,
            "retry_backoff_s": config.llm.retry_backoff_s,
            "extra_body": (
                dict(config.llm.extra_body)
                if config.llm.extra_body is not None
                else None
            ),
        },
        "run": {
            "genome": config.genome,
            "concurrency": config.concurrency,
            "bam_workers": config.bam_workers,
            "max_turns": config.max_turns,
            "max_schema_retries": config.max_schema_retries,
            "variant_timeout_s": config.variant_timeout_s,
            "use_response_format": config.use_response_format,
            "resume": config.resume,
        },
        "prompt_sha256": _sha256_text(config.system_prompt),
        "verdict_schema_sha256": _sha256_text(schema_canonical),
        "tools_sha256": _sha256_text(tools_canonical),
        "tool_names": [t.name for t in tools],
        "variants_csv": str(config.variants_csv),
        "variant_count": variant_count,
    }
    path = config.out_dir / "run_metadata.json"
    if config.resume and path.is_file():
        try:
            existing = json.loads(path.read_text(encoding="utf-8"))
        except (OSError, UnicodeDecodeError, json.JSONDecodeError):
            existing = None
        if isinstance(existing, dict):
            resumed_runs = existing.get("resumed_runs")
            if not isinstance(resumed_runs, list):
                resumed_runs = []
            resumed_runs.append(snapshot)
            existing["resumed_runs"] = resumed_runs
            _write_json_atomic(path, existing)
            return path
    _write_json_atomic(path, snapshot)
    return path


def _write_run_manifest(
    out_dir: Path,
    results: Sequence[VariantResult],
) -> Path:
    """Write `run_manifest.csv` in `out_dir` from `results` and return its path."""
    buf = io.StringIO()
    writer = csv.DictWriter(buf, fieldnames=_MANIFEST_FIELDS)
    writer.writeheader()
    for r in results:
        writer.writerow(
            {
                "variant_id": r.variant_id,
                "status": r.status,
                "verdict": r.verdict if r.verdict is not None else "",
                "p_real": r.p_real if r.p_real is not None else "",
                "confidence": r.confidence if r.confidence is not None else "",
                "turns": r.turns,
                "tool_calls": r.tool_calls,
                "prompt_tokens": r.prompt_tokens,
                "cached_prompt_tokens": r.cached_prompt_tokens,
                "completion_tokens": r.completion_tokens,
                "reasoning_tokens": r.reasoning_tokens,
                "wall_time_s": round(r.wall_time_s, 4),
                "error": r.error if r.error is not None else "",
            }
        )
    path = out_dir / "run_manifest.csv"
    _write_text_atomic(path, buf.getvalue())
    return path


async def adjudicate_variant(
    variant: Variant,
    *,
    client: LLMClient,
    bam_pool: BamPool,
    config: RunConfig,
    tools: Sequence[ToolSpec] = (),
) -> VariantResult:
    """Adjudicate `variant` using `client` and `bam_pool` and return `VariantResult`."""
    tool_map = _index_tools(tools)
    runs_dir = config.out_dir / "runs"
    variant_dir = runs_dir / variant.variant_id
    evidence_path = variant_dir / "evidence.json"
    adjudication_path = variant_dir / "adjudication.json"
    trace_path = variant_dir / "trace.jsonl"

    if config.resume:
        resumed = _resumable_prediction(runs_dir, variant.variant_id)
        if resumed is not None:
            verdict, p_real, confidence = resumed
            (
                prev_turns,
                prev_tools,
                prev_prompt,
                prev_cached,
                prev_comp,
                prev_reason,
                prev_wall,
            ) = _read_prior_terminal_stats(trace_path)
            return VariantResult(
                variant_id=variant.variant_id,
                status="resumed",
                verdict=verdict,
                p_real=p_real,
                confidence=confidence,
                turns=prev_turns,
                tool_calls=prev_tools,
                prompt_tokens=prev_prompt,
                cached_prompt_tokens=prev_cached,
                completion_tokens=prev_comp,
                reasoning_tokens=prev_reason,
                wall_time_s=prev_wall,
            )
    adjudication_path.unlink(missing_ok=True)
    evidence_path.unlink(missing_ok=True)

    variant_dir.mkdir(parents=True, exist_ok=True)
    _append_trace(
        trace_path,
        "run_start",
        {"variant_id": variant.variant_id, "resume": config.resume},
    )

    t_variant = time.monotonic()
    turns = 0
    tool_calls_count = 0
    prompt_tokens = 0
    cached_prompt_tokens = 0
    completion_tokens = 0
    reasoning_tokens = 0
    reasoning_parts: list[str] = []

    tool_schemas = [t.schema for t in tools]
    verdict_format = (
        json_schema_response_format("variant_verdict", VERDICT_JSON_SCHEMA, strict=True)
        if config.use_response_format
        else None
    )
    timer: asyncio.Timeout | None = None

    try:
        async with asyncio.timeout(config.variant_timeout_s) as timer:
            t0 = time.monotonic()
            try:
                evidence = await bam_pool.extract_evidence(
                    variant, genome=config.genome
                )
            except Exception as exc:
                _append_trace(
                    trace_path,
                    "turn_0_extract",
                    {
                        "status": "error",
                        "wall_time_s": round(time.monotonic() - t0, 4),
                        "error": " ".join(str(exc).splitlines()),
                    },
                )
                raise

            _write_json_atomic(evidence_path, evidence)
            _append_trace(
                trace_path,
                "turn_0_extract",
                {
                    "status": "ok",
                    "wall_time_s": round(time.monotonic() - t0, 4),
                    "tumor_depth": evidence["tumor"]["primary_depth"],
                    "tumor_alt": evidence["tumor"]["alt_count"],
                    "normal_depth": evidence["normal"]["primary_depth"],
                    "normal_alt": evidence["normal"]["alt_count"],
                },
            )

            messages = build_initial_messages(
                variant,
                evidence,
                system_prompt=config.system_prompt,
                genome=config.genome,
            )
            logged_msg_count = 0
            in_verdict_retry = False
            has_tool_history = False
            schema_retries = 0

            while True:
                allow_tools = (
                    bool(tool_schemas)
                    and not in_verdict_retry
                    and turns < config.max_turns - 1
                )
                if (
                    bool(tool_schemas)
                    and not allow_tools
                    and not in_verdict_retry
                    and messages[-1]["role"] == "tool"
                ):
                    messages.append(
                        {
                            "role": "user",
                            "content": (
                                "Tool turn limit reached. Return your final "
                                "verdict JSON object now."
                            ),
                        }
                    )

                new_messages = messages[logged_msg_count:]
                logged_msg_count = len(messages)

                send_tools = tool_schemas if (allow_tools or has_tool_history) else None
                send_tool_choice = (
                    "none" if (send_tools is not None and not allow_tools) else None
                )
                t_llm = time.monotonic()
                try:
                    response = await client.chat(
                        messages,
                        tools=send_tools,
                        tool_choice=send_tool_choice,
                        response_format=None if allow_tools else verdict_format,
                    )
                except Exception as exc:
                    _append_trace(
                        trace_path,
                        "llm_turn",
                        {
                            "turn": turns + 1,
                            "status": "error",
                            "new_messages": new_messages,
                            "latency_s": round(time.monotonic() - t_llm, 4),
                            "error": (
                                " ".join(str(exc).splitlines()) or type(exc).__name__
                            ),
                        },
                    )
                    raise
                turns += 1
                prompt_tokens += response.usage.prompt_tokens or 0
                cached_prompt_tokens += response.usage.cached_prompt_tokens or 0
                completion_tokens += response.usage.completion_tokens or 0
                reasoning_tokens += response.usage.reasoning_tokens or 0
                if response.reasoning_content:
                    reasoning_parts.append(response.reasoning_content)

                _append_trace(
                    trace_path,
                    "llm_turn",
                    {
                        "turn": turns,
                        "status": "ok",
                        "model": response.model,
                        "new_messages": new_messages,
                        "prompt_tokens": response.usage.prompt_tokens,
                        "cached_prompt_tokens": response.usage.cached_prompt_tokens,
                        "completion_tokens": response.usage.completion_tokens,
                        "reasoning_tokens": response.usage.reasoning_tokens,
                        "latency_s": round(response.latency_s, 4),
                        "attempts": response.attempts,
                        "finish_reason": response.finish_reason,
                        "reasoning_content": response.reasoning_content,
                        "content": response.content,
                        "tool_calls": [
                            {
                                "id": tc.id,
                                "name": tc.name,
                                "arguments": tc.arguments,
                            }
                            for tc in response.tool_calls
                        ],
                    },
                )

                if response.tool_calls and allow_tools:
                    has_tool_history = True
                    parsed_calls: list[
                        tuple[dict[str, Any] | None, str | None, str]
                    ] = []
                    for tc in response.tool_calls:
                        try:
                            raw_args = json.loads(
                                tc.arguments,
                                parse_constant=_reject_nonfinite_json,
                            )
                            if not isinstance(raw_args, dict):
                                raise ValueError("Tool arguments must be a JSON object")
                            parsed_calls.append((raw_args, None, tc.arguments))
                        except ValueError as exc:
                            err_text = (
                                " ".join(str(exc).splitlines()) or type(exc).__name__
                            )
                            safe_args = json.dumps(
                                {"_invalid_arguments": tc.arguments},
                                separators=(",", ":"),
                            )
                            parsed_calls.append((None, err_text, safe_args))

                    messages.append(
                        {
                            "role": "assistant",
                            "content": response.content,
                            "tool_calls": [
                                {
                                    "id": tc.id,
                                    "type": "function",
                                    "function": {
                                        "name": tc.name,
                                        "arguments": safe_args,
                                    },
                                }
                                for tc, (_, _, safe_args) in zip(
                                    response.tool_calls, parsed_calls, strict=True
                                )
                            ],
                        }
                    )
                    logged_msg_count = len(messages)

                    for tc, (parsed_args, parse_err, _) in zip(
                        response.tool_calls, parsed_calls, strict=True
                    ):
                        tool_calls_count += 1
                        t_tool = time.monotonic()
                        tool_status = "ok"
                        tool_error: str | None = None
                        try:
                            tool = tool_map.get(tc.name)
                            if tool is None:
                                raise ValueError(f"Unknown tool: {tc.name!r}")
                            if parse_err is not None or parsed_args is None:
                                raise ValueError(parse_err or "Invalid tool arguments")
                            tool_output = await bam_pool.run_tool(
                                tool, variant, parsed_args
                            )
                            payload_str = json.dumps(
                                tool_output, separators=(",", ":"), allow_nan=False
                            )
                        except Exception as exc:
                            tool_status = "error"
                            tool_error = (
                                " ".join(str(exc).splitlines()) or type(exc).__name__
                            )
                            payload_str = json.dumps(
                                {"error": tool_error},
                                separators=(",", ":"),
                                allow_nan=False,
                            )

                        _append_trace(
                            trace_path,
                            "tool_call",
                            {
                                "turn": turns,
                                "tool_call_id": tc.id,
                                "name": tc.name,
                                "arguments": tc.arguments,
                                "wall_time_s": round(time.monotonic() - t_tool, 4),
                                "payload_bytes": len(payload_str.encode("utf-8")),
                                "status": tool_status,
                                "error": tool_error,
                            },
                        )
                        messages.append(
                            {
                                "role": "tool",
                                "tool_call_id": tc.id,
                                "content": payload_str,
                            }
                        )
                    continue

                try:
                    verdict_obj = parse_verdict(
                        response.content or "", variant.variant_id
                    )
                except ValueError as exc:
                    _append_trace(
                        trace_path,
                        "schema_error",
                        {
                            "turn": turns,
                            "retry": schema_retries,
                            "error": str(exc),
                        },
                    )
                    if schema_retries >= config.max_schema_retries:
                        raise ValueError(
                            f"Verdict validation failed after "
                            f"{schema_retries + 1} attempt(s): {exc}"
                        ) from exc
                    schema_retries += 1
                    in_verdict_retry = True
                    assistant_text = (
                        response.content
                        if (response.content and response.content.strip())
                        else "(empty response)"
                    )
                    messages.append({"role": "assistant", "content": assistant_text})
                    logged_msg_count = len(messages)
                    messages.append(
                        {
                            "role": "user",
                            "content": (
                                "Your response did not match the required verdict "
                                f"JSON schema ({exc}). Return ONLY a valid JSON "
                                "object matching the schema for variant_id "
                                f"{variant.variant_id!r}."
                            ),
                        }
                    )
                    continue

                reasoning_trace = (
                    "\n\n".join(reasoning_parts)
                    if reasoning_parts
                    else str(verdict_obj["justification"])
                )
                _write_json_atomic(
                    adjudication_path,
                    {
                        "reasoning_trace": reasoning_trace,
                        "verdict_object": verdict_obj,
                    },
                )
                wall_time_s = time.monotonic() - t_variant
                _append_trace(
                    trace_path,
                    "terminal",
                    {
                        "status": "ok",
                        "verdict": verdict_obj["verdict"],
                        "p_real": verdict_obj["p_real"],
                        "confidence": verdict_obj["confidence"],
                        "turns": turns,
                        "tool_calls": tool_calls_count,
                        "prompt_tokens": prompt_tokens,
                        "cached_prompt_tokens": cached_prompt_tokens,
                        "completion_tokens": completion_tokens,
                        "reasoning_tokens": reasoning_tokens,
                        "wall_time_s": round(wall_time_s, 4),
                    },
                )
                return VariantResult(
                    variant_id=variant.variant_id,
                    status="ok",
                    verdict=str(verdict_obj["verdict"]),
                    p_real=float(verdict_obj["p_real"]),
                    confidence=str(verdict_obj["confidence"]),
                    turns=turns,
                    tool_calls=tool_calls_count,
                    prompt_tokens=prompt_tokens,
                    cached_prompt_tokens=cached_prompt_tokens,
                    completion_tokens=completion_tokens,
                    reasoning_tokens=reasoning_tokens,
                    wall_time_s=wall_time_s,
                )
    except Exception as exc:
        wall_time_s = time.monotonic() - t_variant
        timed_out = (
            isinstance(exc, TimeoutError) and timer is not None and timer.expired()
        )
        status = "timeout" if timed_out else "error"
        err_msg = (
            f"Timed out after {config.variant_timeout_s}s"
            if timed_out
            else (" ".join(str(exc).splitlines()) or type(exc).__name__)
        )
        _append_trace(
            trace_path,
            "terminal",
            {
                "status": status,
                "turns": turns,
                "tool_calls": tool_calls_count,
                "prompt_tokens": prompt_tokens,
                "cached_prompt_tokens": cached_prompt_tokens,
                "completion_tokens": completion_tokens,
                "reasoning_tokens": reasoning_tokens,
                "wall_time_s": round(wall_time_s, 4),
                "error": err_msg,
            },
        )
        return VariantResult(
            variant_id=variant.variant_id,
            status=status,
            verdict=None,
            p_real=None,
            confidence=None,
            turns=turns,
            tool_calls=tool_calls_count,
            prompt_tokens=prompt_tokens,
            cached_prompt_tokens=cached_prompt_tokens,
            completion_tokens=completion_tokens,
            reasoning_tokens=reasoning_tokens,
            wall_time_s=wall_time_s,
            error=err_msg,
        )


async def run_adjudication(
    config: RunConfig,
    *,
    tools: Sequence[ToolSpec] = (),
    client: LLMClient | None = None,
) -> list[VariantResult]:
    """Adjudicate all variants in `config.variants_csv` and return their results."""
    _index_tools(tools)
    variants = load_variants(config.variants_csv)
    runs_dir = config.out_dir / "runs"

    needs_extraction = any(
        not (config.resume and _resumable_prediction(runs_dir, v.variant_id))
        for v in variants
    )

    semaphore = asyncio.Semaphore(config.concurrency)
    owns_client = client is None
    active_client = client if client is not None else LLMClient(config.llm)

    async def _run_one(variant: Variant, bam_pool: BamPool) -> VariantResult:
        async with semaphore:
            return await adjudicate_variant(
                variant,
                client=active_client,
                bam_pool=bam_pool,
                config=config,
                tools=tools,
            )

    try:
        with BamPool(
            max_workers=config.bam_workers,
            tumor_bam=config.tumor_bam,
            tumor_bai=config.tumor_bai,
            normal_bam=config.normal_bam,
            normal_bai=config.normal_bai,
        ) as bam_pool:
            if needs_extraction:
                await bam_pool.validate()
            config.out_dir.mkdir(parents=True, exist_ok=True)
            runs_dir.mkdir(parents=True, exist_ok=True)
            _write_run_metadata(config, tools, len(variants))
            results = list(
                await asyncio.gather(*(_run_one(v, bam_pool) for v in variants))
            )
    finally:
        if owns_client:
            await active_client.aclose()

    _write_run_manifest(config.out_dir, results)
    return results


def _reject_nonfinite_json(token: str) -> Any:
    """Raise `ValueError` when JSON contains a non-finite constant `token`."""
    raise ValueError(f"Non-finite JSON constant not allowed: {token}")


def main() -> None:
    """Parse CLI arguments, execute an adjudication run, and print a summary."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "variants_csv",
        type=Path,
        help="blinded CSV with variant_id,chrom,pos,ref,alt columns",
    )
    parser.add_argument("--out-dir", required=True, type=Path)
    parser.add_argument(
        "--base-url",
        required=True,
        help="OpenAI-compatible base URL (e.g. http://127.0.0.1:30000/v1)",
    )
    parser.add_argument("--model", required=True)
    parser.add_argument("--api-key", default=None)
    parser.add_argument("--temperature", type=float, default=0.0)
    parser.add_argument("--seed", type=int, default=None)
    parser.add_argument("--max-tokens", type=int, default=None)
    parser.add_argument("--connect-timeout", type=float, default=10.0)
    parser.add_argument("--read-timeout", type=float, default=300.0)
    parser.add_argument("--max-retries", type=int, default=3)
    parser.add_argument("--retry-backoff", type=float, default=1.0)
    parser.add_argument(
        "--extra-body",
        default=None,
        help="JSON object merged into chat completion requests",
    )
    parser.add_argument("--concurrency", type=int, default=8)
    parser.add_argument("--bam-workers", type=int, default=4)
    parser.add_argument(
        "--max-turns",
        type=int,
        default=6,
        help="maximum investigation/adjudication turns before schema retries",
    )
    parser.add_argument(
        "--max-schema-retries",
        type=int,
        default=2,
        help="additional corrective turns allowed after invalid verdict JSON",
    )
    parser.add_argument("--variant-timeout", type=float, default=None)
    parser.add_argument(
        "--no-response-format",
        action="store_true",
        help="disable JSON-schema response_format constrained decoding",
    )
    parser.add_argument(
        "--no-resume",
        action="store_true",
        help="re-adjudicate variants even if a valid adjudication.json exists",
    )
    parser.add_argument("--genome", default="GRCh38")
    parser.add_argument("--tumor-bam", default=None)
    parser.add_argument("--tumor-bai", default=None)
    parser.add_argument("--normal-bam", default=None)
    parser.add_argument("--normal-bai", default=None)
    args = parser.parse_args()

    extra_body: dict[str, Any] | None = None
    if args.extra_body is not None:
        try:
            parsed = json.loads(args.extra_body, parse_constant=_reject_nonfinite_json)
        except ValueError as exc:
            parser.error(f"--extra-body must be valid JSON: {exc}")
        if not isinstance(parsed, dict):
            parser.error("--extra-body must be a JSON object")
        extra_body = parsed

    try:
        llm_config = LLMConfig(
            base_url=args.base_url,
            model=args.model,
            api_key=args.api_key,
            temperature=args.temperature,
            seed=args.seed,
            max_tokens=args.max_tokens,
            connect_timeout_s=args.connect_timeout,
            read_timeout_s=args.read_timeout,
            max_retries=args.max_retries,
            retry_backoff_s=args.retry_backoff,
            extra_body=extra_body,
        )
        run_config = RunConfig(
            llm=llm_config,
            variants_csv=args.variants_csv,
            out_dir=args.out_dir,
            tumor_bam=args.tumor_bam,
            tumor_bai=args.tumor_bai,
            normal_bam=args.normal_bam,
            normal_bai=args.normal_bai,
            genome=args.genome,
            concurrency=args.concurrency,
            bam_workers=args.bam_workers,
            max_turns=args.max_turns,
            max_schema_retries=args.max_schema_retries,
            variant_timeout_s=args.variant_timeout,
            use_response_format=not args.no_response_format,
            resume=not args.no_resume,
        )
    except ValueError as exc:
        parser.error(str(exc))

    t0 = time.monotonic()
    results = asyncio.run(run_adjudication(run_config))
    elapsed = time.monotonic() - t0

    n_ok = sum(1 for r in results if r.status == "ok")
    n_resumed = sum(1 for r in results if r.status == "resumed")
    n_err = sum(1 for r in results if r.status == "error")
    n_timeout = sum(1 for r in results if r.status == "timeout")
    n_real = sum(1 for r in results if r.verdict == "real")
    n_art = sum(1 for r in results if r.verdict == "artifact")
    tot_prompt = sum(r.prompt_tokens for r in results)
    tot_cached = sum(r.cached_prompt_tokens for r in results)
    tot_comp = sum(r.completion_tokens for r in results)
    tot_reason = sum(r.reasoning_tokens for r in results)
    cache_pct = (100.0 * tot_cached / tot_prompt) if tot_prompt else 0.0

    print(
        f"Adjudication complete in {elapsed:.1f}s: total={len(results)} "
        f"(ok={n_ok}, resumed={n_resumed}, error={n_err}, timeout={n_timeout})"
    )
    print(f"Verdicts: real={n_real}, artifact={n_art}")
    print(
        f"Tokens: prompt={tot_prompt} (cached={tot_cached}, {cache_pct:.1f}%), "
        f"completion={tot_comp}, reasoning={tot_reason}"
    )
    if n_err > 0 or n_timeout > 0:
        sys.exit(1)


if __name__ == "__main__":
    main()
