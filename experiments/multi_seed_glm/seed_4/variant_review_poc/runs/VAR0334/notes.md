VAR0334 chr14:85048685 G>A — working notes (not a deliverable)

Extractor: tumor depth 170, ref 167, alt 3, VAF 1.76%. Normal 75/75 ref, 0 alt.
Alt reads: all 3 REV strand; site BQ 22/27/32 (ref median 42); MAPQ all 60; all 3 within 12-17bp of read end (no alt within 5bp; ref reads: 40/172 within <=10bp, 44/172 <=20bp, so ~26% within 20bp baseline); distinct starts 3/3; no dup/sec/supp; no softclip; NM 1/2/4.

Custom (custom_analysis.py, MD-tag mismatch enumeration):
- Read len70 (start 85048632, MD=43T3G3T0G17): FOUR A mismatches in its last 18bp: rel -9 (BQ37), -5 (BQ42), -1 (BQ22), and the site (BQ32). 4 G->A substitutions clustered in one read tail = not independent somatic events; signature of localized damage/misalignment error mode.
- Read len53 (start 85048669, MD=10G4G37): TWO A mismatches: rel -5 (BQ32) and site (BQ27).
- Read len56 (start 85048641, MD=43G12): only the site mismatch, BQ22, NM=1. The only "clean" alt read.
- No ref read carries A at the site; zero other-base reads. All 3 A's are rev-strand reads near read ends.
- Normal: 75/75 G, no A.

Interpretation: G>A on reverse-mapped reads = C>T on the original molecule (deamination-type damage) OR a strand/end-biased G>A error mode for this platform at read tails. 2/3 alt reads show MULTIPLE G>A mismatches clustered in the same tail region, which cannot be independent somatic events; the error process is demonstrably site-local and strand-specific. Effectively 1 clean supporting read. Normal 0/75 only weakly constrains a 1.8% VAF clone (P(0|1.3 expected)~0.26).

Verdict trend: artifact.
