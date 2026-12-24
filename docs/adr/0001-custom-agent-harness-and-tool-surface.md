# ADR 0001: Custom Agent Harness and Curated Read-Only Tool Surface

- **Status**: Accepted
- **Date**: 2026-12-24

## Context

AVA currently adjudicates variants using an LLM orchestrator and per-variant Claude Code sub-agents backed by a local model ([docs/design.md](../design.md)). In practice, this architecture introduces several limitations for local single-GPU deployment and silent clinical trials:

- **High overhead**: Claude Code injects a large general-purpose coding system prompt and shell/file tools, and every variant spends an initial turn invoking the pileup script over bash.
- **Fragile LLM orchestration**: Dispatching hundreds of variants through an LLM orchestrator leads to dropped variants, manual recovery scripts, and inconsistent concurrency control.
- **Prompt-only blinding**: Sub-agents have full bash/filesystem access and are restricted from reading sibling directories or external resources only via prompt instructions.
- **Weak schema enforcement**: Verdicts rely on the agent writing valid `adjudication.json` files rather than enforced structured outputs.

Inspection of multi-seed runs (`experiments/`) shows that when sub-agents investigate beyond the initial pileup report, nearly all follow-up scripts perform a small set of recurring read-level queries (local sequence context, alt-read mismatch/CIGAR/mate inspection, nearby noise, normal-read checks).

## Decision

1. **Replace the LLM orchestrator and Claude Code with a thin Python `asyncio` harness** in `src/ava/`:
   - Orchestration (reading candidate loci, bounding concurrency, retrying transient failures, enforcing timeouts, resuming interrupted runs, and writing manifests) is handled deterministically in Python.
   - BAM I/O runs in a bounded worker pool with reused BAM handles, decoupled from the async LLM request loop.
2. **Pre-extract Turn-0 evidence**:
   - Compute the initial pileup report (`evidence.json`) in Python before the first LLM call and include it directly in the initial user message, eliminating a wasted turn per variant.
3. **Start with Option A — a curated, read-only genomic tool surface (no shell or arbitrary code execution)**:
   - Expose a small set of typed, flat-argument `pysam` tools for follow-up read-level investigation (e.g., local context/noise window, detailed alt-read/CIGAR/mate inspection, haplotype phasing, normal-window inspection).
   - Keep tool schemas minimal and flat for reliable tool calling across open-weight model families.
   - Defer **Option B (adding an OS/container-sandboxed Python escape hatch)** to a later phase, contingent on empirical error analysis showing borderline variants that typed tools cannot resolve.
4. **Enforce structured verdict output**:
   - Require final verdicts to conform to a JSON Schema (via server-side constrained decoding where supported, with client-side validation and bounded retry fallback) and write `evidence.json` and `adjudication.json` in a format directly consumable by `src/ava/evaluate.py`.

## Consequences

**Positive:**
- **Blinding by construction**: Removing shell, filesystem, and network tools eliminates prompt-only isolation risks without container-sandbox operational overhead in Phase 1.
- **Higher efficiency and reliability**: Deterministic orchestration removes dropped-variant recovery hacks; pre-extracted Turn-0 evidence and in-process `pysam` tools cut token usage and latency.
- **Cross-model compatibility**: Flat, typed tool schemas reduce tool-call failures on ~30B–70B open-weight models and make cross-model benchmarking cleaner.
- **Clean extension path**: Option A is the inner core of Option B; a sandboxed Python tool can be added later without redesigning the harness.

**Negative / Trade-offs:**
- Phase 1 analytical flexibility is bounded by the curated toolset; unanticipated read-level queries require adding a tool (until/unless Option B is adopted).
- AVA owns and maintains its own agent loop, prompt templates, and tool dispatcher (kept intentionally minimal to limit complexity).
