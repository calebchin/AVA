# VAR0004 variant record (adjudicated)

- variant_id: VAR0004
- locus: chr2:152256243 (GRCh38)
- change: T > G
- verdict: real
- p_real: 0.85
- confidence: medium

## Evidence summary (read-level, tumor vs matched normal)

| feature | tumor | normal |
|---|---|---|
| primary depth | 61 | 75 |
| alt reads | 5 (vaf 0.082) | 0 (vaf 0.0) |
| strand fwd/rev (alt) | 3 / 2, Fisher SB p = 1.0 | n/a |
| alt base quality | median 42.0, min 37.0, none < 20 | n/a |
| alt mapping quality | all 60, no MQ0, none < 20 | n/a |
| alt end distance | median 38 bp, none within 5 bp (2 within 30 bp) | n/a |
| alt NM | 1.0 on all reads (variant only mismatch) | n/a |
| alt soft-clip | 0 | n/a |
| distinct fragment starts | 5/5 (~94 bp spread), 0 dups | n/a |

Alt reads start at 152256120, 152256168, 152256181, 152256202, 152256214.

## Notes

- First extractor run hit a transient BGZF header error on the normal BAM; identical re-run succeeded. No shared script was modified and no extractor copy was needed.
- Deliverables: evidence.json and adjudication.json written in this directory.