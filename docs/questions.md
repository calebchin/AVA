# Open Questions for Client & Clinical Team

Questions to clarify before finalizing AVA's silent-trial architecture, input pipeline, and indel design. Each question outlines both the **biological/clinical implications** and the **technical/system implications** so both teams can align on the right trade-offs.

---

## 1. Input File Formats and Reference Genome

**Questions:**
- What alignment file format does the clinical pipeline produce: **BAM** or **CRAM**? Are index files (`.bai` / `.crai`) always generated alongside them?
- Which variant caller(s) generate the candidate list (e.g., Mutect2, Strelka2, VarDict, LoFreq, ensemble)? Are candidate variants supplied as a **VCF** (pre-filter or post-filter)?
- Which exact **reference genome build and FASTA file** (e.g., GRCh38 with/without alt contigs, chr-prefixed vs. unprefixed, or GRCh37/hg19) is used for alignment, and can AVA have read-only local access to that exact `.fa` and `.fai`?

**Biological / Clinical Impact:**
- For indels especially, the same biological insertion or deletion in a repetitive region (such as a homopolymer) can be written at different genomic coordinates depending on the variant caller. Access to the exact reference sequence lets AVA normalize coordinates, inspect flanking sequence context (homopolymers, tandem repeats), and distinguish true somatic mutations from polymerase slippage or mapping artifacts.
- Different callers have distinct failure modes (for example, how they represent complex indels or emit low-VAF candidates), which affects which borderline variants enter review.

**Technical / System Impact:**
- CRAM files *require* the exact reference FASTA used during compression to decode reads in `pysam`; BAM files do not strictly require it for SNVs, but indel normalization and soft-clip comparison still need it.
- Determines how the **VCF ingestion and blinding adapter** must parse, split multi-allelic sites, left-normalize indels, and strip caller `FILTER`/`INFO`/VAF annotations before passing loci to the agent.

**Notes / Decision:**
- _TBD_

---

## 2. Indel and Complex Variant Scope (Target Sizes & Classes)

**Questions:**
- What **indel size range** should AVA cover in the silent trial?
  - Small indels only (e.g., **1–10 bp** or **1–20 bp**)?
  - Medium indels (**20–50 bp**)?
  - Larger indels or structural breakpoints (**>50 bp**)?
- Should AVA also adjudicate **MNVs** (multi-nucleotide variants, e.g., `CC>TT`) and **complex indels** (simultaneous substitution + insertion/deletion, e.g., `ACG>TT`)?
- Are **homopolymer / microsatellite instability (MSI)** loci in scope, or handled separately?

**Biological / Clinical Impact:**
- On standard short-read sequencing (~100–150 bp reads), small indels (1–20 bp) usually sit cleanly inside reads as CIGAR insertions/deletions. Medium-to-large indels (~25–50+ bp) frequently exceed what an aligner will open a gap for, causing supporting reads to **soft-clip** or split across alignments instead—so naive pileup counts dramatically underestimate real variant support.
- Homopolymer and short tandem repeat (STR) regions are the primary source of PCR/sequencing slippage artifacts, yet also harbor clinically important frameshift mutations (e.g., in MSI-high tumors).

**Technical / System Impact:**
- **1–20 bp indels**: Can be handled cleanly with window-based CIGAR classification, left-alignment, and repeat-context features.
- **20–50+ bp indels**: Require additional soft-clip breakpoint clustering, mate insert-size (`TLEN`) analysis, or split-read (`SA` tag) inspection—substantially increasing extractor and tool complexity.
- **MNVs / complex events**: Require multi-base haplotype matching across each read rather than single-base or pure insert/delete matching.

**Notes / Decision:**
- _TBD_

---

## 3. Assay Type, Sample Pairing, and Case Volume

**Questions:**
- Is the silent trial running on a **targeted gene panel**, **whole-exome sequencing (WES)**, or **whole-genome sequencing (WGS)**? What is the typical sequencing depth (tumor and normal)?
- Are all cases **matched tumor-normal**, or are **tumor-only** cases also in scope?
- Roughly how many **cases per day/week** and how many **candidate (or borderline) variants per case** will AVA process? What turnaround time is expected (even in shadow mode)?

**Biological / Clinical Impact:**
- Targeted panels often run at very high depth (500×–2,000×+) with UMI/amplicon or hybrid-capture characteristics and low VAF limits (1–5%), whereas WGS typically runs at 30×–100× with different noise patterns (e.g., low-mappability regions, mate overlaps).
- In **tumor-only** cases, AVA loses the matched-normal check—a key feature currently used to catch germline variants and systematic sequencing/mapping artifacts present in both samples.

**Technical / System Impact:**
- Directly determines single-GPU (**1× H100**) capacity planning: batch concurrency, KV-cache sizing, and whether AVA processes every caller variant or only a borderline pre-filtered tier.
- Very high depth (e.g., 2,000× panel loci) requires careful read sampling and payload caps so per-variant evidence does not overflow the model's context window or bottleneck BAM I/O.
- Tumor-only support requires making the normal BAM optional across extraction, tools, and prompts.

**Notes / Decision:**
- _TBD_

---

## 4. Clinical Operating Point and Error Asymmetry

**Questions:**
- In this diagnostic setting, how should we weigh **false negatives** (missing a real somatic variant) versus **false positives** (passing an artifact)?
- Do **clinically actionable genes/hotspots** require a stricter sensitivity threshold than the rest of the assay?
- For eventual clinical use (and silent-trial analysis), is a binary call (`real` vs. `artifact`) sufficient, or is a **3-way triage** (`real`, `artifact`, `uncertain / escalate to human IGV`) more useful?

**Biological / Clinical Impact:**
- Missing a genuine somatic driver mutation in a cancer diagnostic panel can change patient management, whereas a small number of false positives may be caught by downstream review—or vice versa, too many false positives defeat the purpose of automation.
- A 3-way triage lets AVA auto-clear clear real/artifact calls while focusing molecular pathologist / bioinformatician IGV review on genuinely ambiguous loci.

**Technical / System Impact:**
- Guides model selection, prompt tuning, and probability (`p_real`) calibration.
- Determines whether evaluation tracks only binary F1/accuracy or also **coverage vs. accuracy** curves at specific sensitivity targets (e.g., ≥99% recall on actionable variants with an escalation band).

**Notes / Decision:**
- _TBD_

---

## 5. Silent-Trial Ground Truth, Blinding, and Reconciliation

**Questions:**
- What serves as **ground truth** during the silent trial (e.g., routine human IGV review sign-out, dual-reviewer consensus, or orthogonal confirmation)?
- How should AVA's verdicts and reasoning traces be stored and reconciled against human sign-out so AVA **cannot influence clinical decisions** during the trial, and human reviewers remain blinded to AVA?
- Are there specific disagreement categories or audit fields the clinical team wants logged for post-trial review?

**Biological / Clinical Impact:**
- True prospective validation requires strict two-way blinding during the trial: clinical sign-out must remain completely unaffected by AVA, and AVA must remain blind to human calls and caller `FILTER` flags.
- Capturing structured reasoning traces alongside human IGV notes makes discordant cases far easier for pathologists and bioinformaticians to adjudicate in retrospective review.

**Technical / System Impact:**
- Defines the **shadow-mode integration** (asynchronous post-pipeline trigger that never blocks clinical reporting), the **audit bundle schema** per case, and the offline **concordance & drift reporting** pipeline.

**Notes / Decision:**
- _TBD_

---

## 6. Data Governance, PHI, and Infrastructure Boundary

**Questions:**
- Where will the GPU server (1× H100) live relative to the clinical BAM/VCF storage (same on-prem network / cluster, read-only mount)?
- What **de-identification / PHI rules** apply to logs, reasoning traces, and telemetry databases?
- How long must silent-trial audit bundles (inputs, verdicts, traces, model versions) be retained?

**Biological / Clinical Impact:**
- Protects patient privacy and ensures the silent trial satisfies institutional clinical governance and regulatory documentation expectations.

**Technical / System Impact:**
- Confirms fully air-gapped / localhost-only SGLang inference and local-only telemetry (no external SaaS observability), pseudonymous case/variant IDs in all logs, and immutable run provenance (model digest, git SHA, config hash).

**Notes / Decision:**
- _TBD_
