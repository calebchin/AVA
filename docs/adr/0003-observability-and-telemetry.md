# ADR 0003: Local-First Observability and Telemetry

- **Status**: Accepted
- **Date**: 2026-12-24

## Context

Running AVA through Claude Code does not expose structured token counts, prefix-cache hit rates, per-turn latencies, tool execution times, or complete run provenance. To optimize model selection and harness design—and later satisfy clinical auditability in a silent trial—AVA needs customizable, reproducible observability without sending any genomic or clinical metadata to external services.

## Decision

1. **Emit local, self-contained telemetry artifacts for every adjudication run**:
   - **Run metadata (`run_metadata.json`)**: git SHA, AVA version, model identifier and quantization/server info, prompt and tool-schema content hashes, inference configuration (`temperature`, `seed`, `max_turns`, token limits, concurrency), and input references.
   - **Per-variant execution trace (`<variant_id>/trace.jsonl`)**: append-only newline-delimited JSON logging every step of the variant lifecycle:
     - Turn-0 feature extraction wall-clock time and status.
     - Each LLM turn: messages/roles sent, prompt tokens, cached prompt tokens (prefix-cache hit rate), completion tokens, reasoning tokens (when available), turn wall-clock latency (and TTFT when streaming is enabled), raw reasoning text, assistant content, tool calls, and any schema validation retries/errors.
     - Each tool invocation: tool name, arguments, wall-clock duration, payload byte size, and status/error.
     - Terminal event: final status (`ok`, `error`, `timeout`), total turns, total tokens, total wall time.
   - **Run manifest (`run_manifest.csv`)**: per-variant verdict summary, status, turn count, token totals, and wall time alongside aggregate run statistics.
2. **Keep engine-level GPU telemetry decoupled via Prometheus**:
   - Collect GPU KV-cache utilization, queue depth, throughput (`tok/s`), and cache hit ratios from SGLang's native `/metrics` endpoint externally during benchmark and silent-trial runs rather than embedding a monitoring daemon in AVA.
3. **Preserve PHI safety and future extensibility**:
   - Use only pseudonymous identifiers (`variant_id`, `case_id`) in all telemetry files.
   - Keep `trace.jsonl` as the canonical source of truth; downstream SQLite/Parquet indexing or OpenTelemetry export can be layered on in a later phase for multi-case silent-trial reporting without changing the core schema.

## Consequences

**Positive:**
- Full provenance and step-level auditability for both open-weight model benchmarking (accuracy vs. latency/tokens/turns) and clinical silent-trial review.
- Zero external infrastructure or cloud dependencies; safe for air-gapped clinical environments.
- Trivially inspectable with standard Python/CLI tools and cleanly separated from `adjudication.json` (preserving compatibility with `src/ava/evaluate.py`).

**Negative / Trade-offs:**
- Logging full per-turn payloads increases disk usage per run (mitigated by capping tool payload sizes and optionally compressing archived runs).
- Measuring exact time-to-first-token (TTFT) requires SSE streaming (`stream=True`) on chat completions; non-streaming mode records total turn latency only.
- Querying across thousands of variants in a prolonged silent trial will eventually benefit from an indexing/export step (e.g., SQLite or Parquet) built on top of `trace.jsonl`.
