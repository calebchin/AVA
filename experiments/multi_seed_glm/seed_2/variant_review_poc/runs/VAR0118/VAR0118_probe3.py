"""Authoritative per-read dump at VAR0118 center + offset -7 (77064406)."""
import sys, collections
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

POS0 = 77064413 - 1
M7 = POS0 - 7
bt = bam_access.open_tumor()
seen = {}
r2q_cache = {}
for col in bt.pileup("chr7", POS0, POS0 + 1, stepper="nofilter", max_depth=1_000_000,
                     min_base_quality=0, truncate=True):
    assert col.reference_pos == POS0
    for pr in col.pileups:
        aln = pr.alignment
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
            continue
        ci = pr.query_position
        if ci is None:
            continue
        center = aln.query_sequence[ci].upper()
        try:
            md = aln.get_tag("MD")
        except KeyError:
            md = None
        try:
            nm = int(aln.get_tag("NM"))
        except KeyError:
            nm = None
        r2q = {r: q for q, r in aln.get_aligned_pairs(matches_only=True)}
        q7 = r2q.get(M7)
        b7 = aln.query_sequence[q7].upper() if (q7 is not None and aln.query_sequence) else "."
        seen.setdefault(aln.query_name + ("|R" if aln.is_reverse else "|F"),
                        dict(center=center, m7=b7, md=md, nm=nm, rev=aln.is_reverse,
                             mapq=int(aln.mapping_quality), start=int(aln.reference_start),
                             cigar=aln.cigarstring, tlen=int(aln.template_length),
                             readlen=aln.query_length))
print(f"primary distinct reads overlapping center (tumor): {len(seen)}")
agg = collections.Counter()
for name, e in sorted(seen.items()):
    agg[(e["center"], e["m7"], e["rev"])] += 1
print("counts (center, m7base, rev):")
for k, v in sorted(agg.items()):
    print("   ", k, v)
print("\nall reads whose m7 base is C (name, center, md, nm, cigar, rev, mapq, tlen):")
for name, e in sorted(seen.items()):
    if e["m7"] == "C":
        print(f"   {name} center={e['center']} md={e['md']} nm={e['nm']} {e['cigar']} rev={e['rev']} mq={e['mapq']} tlen={e['tlen']} start={e['start']} len={e['readlen']}")
print("\nMD strings of the 7 center-A (alt) reads verbatim:")
for name, e in sorted(seen.items()):
    if e["center"] == "A":
        print(f"   {name} md={e['md']} nm={e['nm']} {e['cigar']} rev={e['rev']} mq={e['mapq']} tlen={e['tlen']} start={e['start']} len={e['readlen']} m7={e['m7']}")
bt.close()