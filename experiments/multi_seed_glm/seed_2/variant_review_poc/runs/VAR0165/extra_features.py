#!/usr/bin/env python
"""Custom (VAR0165-specific) read-level features, derived from the shared
bam_access helper ONLY. Computes supplemental views the stock extractor lacks:
  1. sequencing-cycle position of the variant base in each alt/ref read
     (forward read -> qpos from read start; reverse read -> qpos from read end),
     to test for a cycle/start-of-read artifact signature.
  2. ref-read NM distribution (to compare against the alt-read NM).
  3. the mate reads of alt-supporting fragments: do they overlap the site and
     if so, do they also support the ALT (a real SNV shows up in both mates
     where they overlap; an edge/cycle artifact usually does not).
  4. window context: mismatch (non-ref) counts at the 4 neighbouring positions
     +/-3bp, to spot a local damage/artifact cluster.
"""
import json, sys, os, statistics as st, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr5", 31087592, "A", "C"
POS0 = POS1 - 1
OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0165/extra_features.json"

def cycle_pos(aln, qpos):
    """Sequencing-cycle index (1-based from the 5' end of the read)."""
    return qpos + 1 if not aln.is_reverse else (aln.query_length - qpos)

def collect(bam, tag):
    rec = {}
    rows = []
    mates = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            base = aln.query_sequence[qpos].upper()
            bq = int(aln.query_qualities[qpos]) if aln.query_qualities is not None else None
            rows.append(dict(base=base, bq=bq, mapq=int(aln.mapping_quality),
                             rev=aln.is_reverse, qpos=qpos, cycle=cycle_pos(aln, qpos),
                             qlen=aln.query_length, nm=aln.get_tag("NM")
                             if aln.has_tag("NM") else None,
                             name=aln.query_name, ref_start=int(aln.reference_start),
                             cigar=aln.cigarstring))
    rec["tag"] = tag
    rec["depth_primary"] = len(rows)
    alt = [r for r in rows if r["base"] == ALT]
    ref = [r for r in rows if r["base"] == REF]
    rec["n_alt"], rec["n_ref"] = len(alt), len(ref)
    rec["alt_cycles"] = [r["cycle"] for r in alt]
    rec["ref_cycles"] = [r["cycle"] for r in ref]
    rec["ref_nm_median"] = st.median([r["nm"] for r in ref if r["nm"] is not None]) if ref else None
    rec["ref_nm_lt_altNM"] = None
    rec["alt_rows"] = [dict(name=r["name"], strand=("-" if r["rev"] else "+"),
                            bq=r["bq"], mapq=r["mapq"], qpos=r["qpos"], cycle=r["cycle"],
                            qlen=r["qlen"], nm=r["nm"], ref_start=r["ref_start"],
                            cigar=r["cigar"]) for r in alt]
    # mates of alt fragments: do they overlap the site and what base do they carry?
    alt_names = {r["name"] for r in alt}
    mate_info = []
    for name in alt_names:
        for aln in bam.fetch(CHROM, POS0, POS0 + 1):
            if aln.query_name != name or aln.is_secondary or aln.is_supplementary:
                continue
            # fetch() with no mate handling returns the same read; capture all alignments
            # of this query at the locus, tag which one is the mate by checking each row we
            # already walked in the pileup is included; simplest: record every alignment.
            qpos = aln.get_aligned_pairs(matches_only=False)
            base = bq = q = None
            for p, qp in qpos:
                if p == POS0 and qp is not None and aln.query_sequence is not None:
                    base = aln.query_sequence[qp].upper()
                    bq = int(aln.query_qualities[qp]) if aln.query_qualities else None
                    q = cycle_pos(aln, qp)
            mate_info.append(dict(name=name, ref_start=int(aln.reference_start),
                                  rev=aln.is_reverse, second=aln.is_read2,
                                  spans_site=base is not None, base=base, bq=bq,
                                  cycle=q, mapq=int(aln.mapping_quality)))
    rec["mate_overlaps"] = mate_info
    # window context: non-ref counts at neighbours +/-3
    ctx = {}
    for p in range(POS0 - 3, POS0 + 4):
        if p < POS0 or p > POS0:
            cnt = collections.Counter()
            n = 0
            for col in bam.pileup(CHROM, p, p + 1, truncate=True, stepper="nofilter",
                                  max_depth=1_000_000, min_base_quality=0,
                                  ignore_overlaps=False):
                if col.reference_pos != p:
                    continue
                for pr in col.pileups:
                    aln = pr.alignment
                    if aln.is_secondary or aln.is_supplementary or aln.is_duplicate:
                        continue
                    qp = pr.query_position
                    if qp is None or aln.query_sequence is None:
                        continue
                    cnt[aln.query_sequence[qp].upper()] += 1
                    n += 1
            ctx[p + 1] = dict(n=n, counts=dict(cnt))
    rec["window_counts"] = ctx
    return rec

out = {}
for tag, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    try:
        out[tag] = collect(bam, tag)
    finally:
        bam.close()

with open(OUT, "w") as fh:
    json.dump(out, fh, indent=2)

for tag in ("tumor", "normal"):
    r = out[tag]
    print(f"[{tag}] depth={r['depth_primary']} alt={r['n_alt']} ref={r['n_ref']}")
    print(f"  alt cycles(5'-based) = {sorted(r['alt_cycles'])}")
    print(f"  ref cycle median = {st.median(r['ref_cycles']) if r['ref_cycles'] else None}, "
          f"ref NM median = {r['ref_nm_median']}")
    for m in r["mate_overlaps"]:
        print(f"  mate frag {m['name']} start={m['ref_start']} read2={m['second']} "
              f"spans_site={m['spans_site']} base={m['base']} bq={m['bq']} "
              f"cycle={m['cycle']} mapq={m['mapq']}")
    print(f"  window counts: {json.dumps(r['window_counts'])}")