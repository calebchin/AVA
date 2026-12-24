# AVA Design

AVA (Agentic Variant Adjudication) automates read-level review of candidate somatic single-nucleotide variants (SNVs) in cancer diagnostic sequencing. It targets borderline variants where fixed variant-allele-frequency (VAF) and depth cutoffs cannot reliably separate genuine mutations from sequencing or alignment artifacts. AVA runs zero-shot (no task-specific training), supports locally deployed open-weight models as well as cloud models, and produces an auditable reasoning trace for every call.

## Workflow

1. **Orchestration**: An orchestrator reads a blinded list of candidate loci (`variant_id`, `chrom`, `pos`, `ref`, `alt`) and launches one independent sub-agent per variant.
2. **Read-level feature extraction**: Each sub-agent runs a pileup feature extractor against the tumor and matched-normal alignment files (BAM) at its assigned locus. The initial report summarizes:
   - Depth, REF/ALT/other base counts, and VAF
   - Strand balance of variant-supporting reads (and Fisher's exact test)
   - Base quality and mapping quality distributions (including MQ0 reads)
   - Position of the variant within reads (clustering near read ends)
   - Per-read mismatch counts (`NM`) and soft-clipping
   - Distinct fragment starts vs. duplicate, secondary, and supplementary reads
   - Presence of the alternate allele in the matched-normal sample
3. **Iterative investigation**: When the initial panel is ambiguous, the sub-agent asks a targeted question, writes and executes custom analysis scripts against the aligned reads (for example, checking flanking sequence context or alternate-alignment flags), inspects the results, and iterates as needed.
4. **Adjudication**: The sub-agent integrates all evidence and writes two outputs in its workspace:
   - `evidence.json`: extracted pileup features and any derived evidence.
   - `adjudication.json`: a full reasoning trace and a structured verdict (`real` or `artifact`, estimated probability `p_real`, `confidence`, decisive features, and justification).

## Blinding and Isolation

- Each sub-agent runs in its own private working directory and is given only its single locus and read access to the alignment files.
- Truth labels, variant-caller annotations (`FILTER`, caller VAF/depth), and the full variant list are withheld from sub-agent prompts and workspaces.
- Restrictions against reading sibling variant directories, exploring outside the workspace, or using external databases and web lookups are currently enforced through sub-agent instructions rather than OS-level sandboxing.

## Evaluation

Scoring runs in a separate step after adjudication completes. An evaluator compares each variant's `adjudication.json` verdict against a ground-truth labeled CSV and outputs per-variant scores plus summary metrics (accuracy, precision, recall, F1, specificity, and TP/TN/FP/FN counts), broken out by evaluation subset (e.g., `borderline` and `easy_control`).

## Architecture Decision Records

- [ADR 0001: Custom Agent Harness and Curated Read-Only Tool Surface](adr/0001-custom-agent-harness-and-tool-surface.md)
- [ADR 0002: OpenAI-Compatible Inference Backend with SGLang](adr/0002-openai-compatible-sglang-inference.md)
- [ADR 0003: Local-First Observability and Telemetry](adr/0003-observability-and-telemetry.md)
