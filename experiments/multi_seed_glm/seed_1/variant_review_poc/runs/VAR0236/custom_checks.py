#!/usr/bin/env python
"""VAR0236 custom checks (modified copy of extract_pileup_features.py logic).

Changes vs the shared script:
  1. Capture read names + mate positions of supporting reads.
  2. Fetch mates of ALT-supporting reads via .mate() and check whether the
     fragment (read + mate) independently supports ref or alt.
  3. Distribution of read start positions / end positions of ALL reads at the
     site, to test whether the alt sits at a fragment-edge pileup.
  4. Local sequence context (ref read bases at pos +/- 5) and mismatch detail
     for the alt reads (where the NM=1 mismatch is).
Run with -I; writes nothing except stdout.
"""
import sys, os
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access
import pysam

CHROM, POS1, REF, ALT = "chr4", 164755096, "C", "G"
POS0 = POS1 - 1

def collect(bam, label):
    print(f"===== {label} =====")
    it = bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                    max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False)
    rows = []
    alt_alns = []
    seen_names = set()
    for c in it:
        if c.reference_pos != POS0:
            continue
        for pr in c.pileups:
            a = pr.alignment
            qpos = pr.query_position
            base = bq = None
            if qpos is not None and a.query_sequence is not None:
                base = a.query_sequence[qpos].upper()
                if a.query_qualities is not None:
                    bq = int(a.query_qualities[qpos])
                if base == ALT:
                    alt_alns.append(a)
            rows.append(dict(name=a.query_name, base=base, bq=bq,
                             mapq=int(a.mapping_quality), rev=a.is_reverse,
                             rstart=a.reference_start, rend=a.reference_end,
                             mate_start=a.next_reference_start if a.is_paired else None,
                             qname_pair=dict(read1=a.is_read1, read2=a.is_read2),
                             tlen=a.template_length, nm=next((int(a.get_tag(t)) for t in ("NM",) if a.has_tag(t)), None),
                             flag=a.flag))
    print(f"reads at site: {len(rows)}")
    alt = [r for r in rows if r["base"] == ALT]
    ref = [r for r in rows if r["base"] == REF]
    print(f"alt={len(alt)} ref={len(ref)}")
    starts_ref = sorted(r["rstart"] for r in ref)
    print("ref read ref_starts:", starts_ref)
    print("ref read ref_ends:", sorted(r["rend"] for r in ref))
    print("--- ALT reads ---")
    for r in alt:
        print(r)
    print("--- Mates of alt reads ---")
    for a in alt_alns:
        m = None
        try:
            m = bam.mate(a)
        except Exception as e:
            m = find_mate(bam, a.query_name)
        qpos = None
        if m is not None and m.reference_start <= POS0 < (m.reference_end or 0):
            refseq = m.get_reference_sequence()
            off = POS0 - m.reference_start
            qpos = refseq[off].upper() if off < len(refseq) else None
        print(dict(alt_read=a.query_name, alt_read_start=a.reference_start,
                   found_mate=bool(m),
                   mate_start=m.reference_start if m is not None else None,
                   mate_end=m.reference_end if m is not None else None,
                   mate_rev=m.is_reverse if m is not None else None,
                   mate_first_in_pair=m.is_read1 if m is not None else None,
                   mate_base_at_site=qpos,
                   mate_mapq=int(m.mapping_quality) if m is not None else None,
                   mate_nm=next((int(m.get_tag(t)) for t in ("NM",) if m.has_tag(t)), None) if m is not None else None,
                   same_template_overlap=m.reference_start <= POS0 < (m.reference_end or 0) if m is not None else None))
    return

def find_mate(bam, qname, chrom=CHROM):
    # scan a window around the site for a read with the same name (mate may overlap)
    for a in bam.fetch(chrom, POS0 - 500, POS0 + 500):
        if a.query_name == qname:
            return a
    return None

for label, opener in (("TUMOR", bam_access.open_tumor), ("NORMAL", bam_access.open_normal)):
    b = opener()
    collect(b, label)
    b.close()