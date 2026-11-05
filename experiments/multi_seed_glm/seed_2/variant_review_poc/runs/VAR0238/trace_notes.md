# Adjudication trace for VAR0238 (chr14:94761506 T>C) -- working notes, private

## Pipeline status
- Official extractor failed twice with a transient remote-BAM index-seek error
  ("Failed to seek to offset ... Illegal seek"); a direct pysam retry succeeded,
  and a third run of the official extractor completed and wrote evidence.json.
- Modified copy (VAR0238_extractor.py) kept unchanged in functionality; extra
  features derived in extra.py -> extra_features.json: ref-read NM baseline,
  ref-read BQ control, other-base composition, and a +/-60bp neighborhood
  primary-read base-composition scan (BQ>=13) to test for local misalignment.

## Observations
- TUMOR: depth 122 (primary), ref 106, alt 15, other 1, VAF 12.4%.
- Alt strands 6 fwd / 9 rev; Fisher strand-bias p = 1.0 (no bias). Ref strands
  44/62 also balanced.
- Alt BQ: median 42, min 32; zero reads BQ<20. Ref BQ median 42 (min 11) --
  alt bases among the highest-quality bases at the site.
- Alt MAPQ: all 15 at 60; zero MQ0 or MQ<20. Ref MAPQ also all 60.
- NM: every alt read has NM = 1 (exactly the variant mismatch, no extra
  mismatches); softclip 0 on all 15.
- End distance: mean 30, median 29, min 0, max 64; only 1/15 within 5bp of an
  end (that one also BQ 32); 8/15 within the 30bp SOP window (expected ~2/3 by
  random placement on ~150bp reads -- consistent with random, not clustered).
- 15/15 distinct fragment starts spread over ~90bp (94761393-94761485); 1
  duplicate read; 0 secondary/supplementary. No duplicate stack.
- NORMAL: depth 54, ref 54, alt 0 (VAF 0.0). A germline het or a shared artifact
  would be ~25/54; complete absence rules out germline and normal-side noise.

### Derived features (extra.py -> extra_features.json)
- Tumor ref-read NM baseline: n=106, median 0, mean 0.151 (96 at NM=0, 6 at NM=1,
  3 at NM=2, 1 at NM=4). Alt reads are uniformly NM=1 -- i.e. exactly ONE extra
  mismatch on each alt read, which is the variant call itself. No excess
  mismatch burden / misalignment on alt reads.
- Other bases at the site: only a single 'A' (1/122); pileup is two-horse T vs C.
- Neighborhood +/-60bp primary-read base-composition scan (min BQ 13): every
  position in 94761446-94761566 is a full consensus (all reads agree on one
  base) in BOTH tumor and normal, with matching base identities between the two
  samples (counts proportional to depth). The ONLY sample-divergent position in
  the window is 94761506 itself (tumor C=15/122 vs normal C=0/54). No local
  misalignment cluster, no neighboring low-level noise, no context artifact.
- Normal ref-read NM baseline: median 0, mean 0.13 -- normal is also cleanly aligned.

## Interpretation
- Every classical artifact signature is absent or near-absent: no strand bias,
  no low BQ/MQ, no end-clustering beyond chance, no soft-clipping/misalignment
  (NM=1 uniformly), no duplicate stack, both strands, many independent
  fragments.
- 15 alt reads at BQ>=32, MQ60, independent fragments: binomial expectation for
  random error at BQ>=32 (p<=6e-4) in 122 reads is ~0.07 reads; 15 reads by
  sequencing error is effectively impossible.
- Normal alt 0/54 also rejects a germline or panel artifact.
- Caveat: at 15 alt reads / 12.4% VAF this is a classic low-VAF somatic call
  profile; evidence quality is uniform and high, so "real" with good confidence.

- Binomial check: random sequencing error at BQ>=32 (p<=6e-4 per base) across
  ~122 reads predicts <0.1 alt reads; 15 observed. Combined with NM=1 uniformly
  (single clean mismatch), MQ 60, and no strand/end/duplicate structure, the alt
  reads cannot be a systematic technical artifact of typical kinds. The only
  plausible artifact families left (context-driven, enzyme/processing damage)
  are not supported by the balanced strand and read-position spreads.

## Verdict
- real; p_real ~0.93; confidence medium (modest alt read count is the only
  limiting factor; every read-level check passes).