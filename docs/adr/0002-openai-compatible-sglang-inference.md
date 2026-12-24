# ADR 0002: OpenAI-Compatible Inference Backend with SGLang

- **Status**: Accepted
- **Date**: 2026-12-24

## Context

AVA previously ran local open-weight models (such as `gemma4:31b`) via Ollama. Ollama is optimized for interactive single-user local usage rather than high-throughput batch adjudication on a dedicated GPU (e.g., 1× H100 80 GB): it lacks RadixAttention-style cross-request prefix caching, high-concurrency continuous batching, fast grammar-constrained decoding, and production Prometheus telemetry.

At the same time, AVA aims to benchmark multiple open-weight model families (e.g., ~30B dense models in BF16/FP8, ~70B quantized dense models, and sparse MoE models, including both standard instruct and reasoning/"thinking" checkpoints) to identify the best accuracy-vs-throughput trade-off on a single H100.

## Decision

1. **Adopt SGLang as the primary local inference server** for 1× H100 deployment:
   - Leverage **RadixAttention** automatic prefix caching so the shared system prompt and tool schemas (and multi-turn prefixes) are cached in GPU HBM across concurrent variant trajectories.
   - Use **continuous batching** driven by AVA's async worker pool to saturate GPU compute.
   - Use SGLang's native **constrained decoding** (XGrammar / JSON Schema `response_format`) for reliable structured verdict generation.
2. **Communicate strictly through the OpenAI-compatible HTTP API (`/v1/chat/completions`)**:
   - Do not couple `src/ava/` to SGLang-specific Python SDKs or server internals.
   - Any OpenAI-compatible local engine (such as **vLLM**) can be swapped in via configuration if a specific open-weight checkpoint has better day-0 model or tool-parser support there.
3. **Support heterogeneous open-weight model capabilities uniformly**:
   - Configuration specifies `base_url`, `model`, `temperature`, `seed`, `max_tokens`, optional reasoning/thinking parameters, and whether JSON-schema constrained decoding is enabled.
   - Parse and store separate reasoning traces (e.g., `reasoning_content`) alongside final assistant content when returned by thinking models.
   - Keep inference strictly local (localhost or internal network only) with zero external API calls required.

## Consequences

**Positive:**
- Substantial throughput gains on 1× H100 from continuous batching, FP8 support, and prefix caching across hundreds of variants sharing identical instructions.
- Engine and model portability: benchmarking new open-weight checkpoints across SGLang or vLLM requires only server/config changes, not harness rewrites.
- Satisfies local-only data governance required for clinical silent trials.

**Negative / Trade-offs:**
- SGLang runs as an external server process whose lifecycle, GPU memory tuning (`--mem-fraction-static`, FP8 quantization, max context length), and model-specific `--tool-call-parser` / `--reasoning-parser` flags must be managed and documented per model.
- Continuous batching can introduce minor floating-point nondeterminism even at `temperature=0` unless deterministic batch-invariant modes are enabled (at a throughput cost); multi-seed stability checks remain important.
- Adds a lightweight async HTTP client dependency to `pyproject.toml` (e.g., `httpx`).
