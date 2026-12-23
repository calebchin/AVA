# Ideas and Future Work

Running list of ideas raised during development for future consideration.

- **Sub-agent sandboxing**: Enforce workspace isolation (blocking access to sibling variant directories and the wider filesystem) and disallow external network/database lookups at the OS or container level, rather than relying solely on prompt instructions.
- **Pileup feature extraction fixes (revisit during optimization)**:
  - **Overlapping mate pairs**: `bam.pileup(..., ignore_overlaps=False)` counts overlapping R1/R2 mates from one fragment twice in depth, base counts, strand counts, and Fisher's exact test, and `alt_distinct_fragment_starts` deduplicates by `ref_start` rather than fragment/read name (`query_name`).
  - **VAF denominator vs. `primary_depth`**: `vaf_from_reads` divides by `ref_count + alt_count` while `primary_depth` includes `other_base_count` (and the CLI summary omits `other_base_count`).
  - **`del_or_skip_count` filtering**: Currently counts across all reads (including duplicates, secondary, supplementary, and QC-fail), unlike `ref_count`/`alt_count`/`primary_depth`.
  - **`alt_read_table` truncation**: Slicing `alt_reads[:200]` silently truncates coordinate-sorted reads at high depth (biasing `ref_start`/`end_dist`) with no truncation indicator in the JSON.
