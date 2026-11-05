import sys, os, json, statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

ch, pos1, ref, alt = "chr7", 95038129, "T", "A"
pos0 = pos1 - 1

bt = bam_access.open_tumor()
alns = []
for col in bt.pileup(ch, pos0, pos0+1, truncate=True, stepper="nofilter",
                     max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
    if col.reference_pos != pos0:
        continue
    alns = [pr.alignment for pr in col.pileups]

# ref read length + strand structure
ref_l, ref_l_f, ref_l_r = [], [], []
for a in alns:
    if a.is_duplicate or a.is_secondary or a.is_supplementary or a.is_qcfail:
        continue
    l = a.query_length or 0
    ref_l.append(l)
    (ref_l_f if not a.is_reverse else ref_l_r).append(l)

def agg(v):
    return dict(n=len(v), mean=round(float(st.mean(v)),1) if v else None,
                median=float(st.median(v)) if v else None,
                min=min(v) if v else None, max=max(v) if v else None)

print("ref qlen all:", agg(ref_l))
print("ref qlen fwd:", agg(ref_l_f), " rev:", agg(ref_l_r))
lengths_hist = {}
for l in ref_l:
    lengths_hist[l] = lengths_hist.get(l, 0) + 1
print("ref qlen hist sorted:", sorted(lengths_hist.items()))

# alt reads: list every mismatch (position relative to variant, base, BQ)
for a in alns:
    if a.is_duplicate or a.is_secondary or a.is_supplementary or a.is_qcfail:
        continue
    if a.query_sequence is None: continue
    # base at site
    qpos = None
    for qr, rr in a.get_aligned_pairs(matches_only=True):
        if rr == pos0:
            qpos = qr
            break
    if qpos is None: continue
    base = a.query_sequence[qpos].upper()
    if base != alt: continue
    bq = a.query_qualities[qpos] if a.query_qualities else None
    refseq = a.get_reference_sequence()
    mm = []
    for qr, rr in a.get_aligned_pairs(matches_only=True):
        b = a.query_sequence[qr].upper()
        rb = refseq[rr - a.reference_start].upper()
        if b != rb:
            mm.append((rr - pos0, b, rb, int(a.query_qualities[qr]) if a.query_qualities else None))
    tail3 = a.query_length - 1 - qpos
    print("ALT read start=%d qpos=%d qlen=%d tail3bp=%d bq=%d nm=%s fwd=%s" %
          (a.reference_start, qpos, a.query_length, tail3, bq, a.get_tag("NM") if a.has_tag("NM") else None, not a.is_reverse))
    print("   mismatches(relvar, readbase, refbase, bq):", mm)
    # 3' tail sequence around variant
    print("   ref seq context:", ref_seq_ctx(refseq, a.reference_start, pos0) if False else "")
    s0 = max(0, qpos - 10); s1 = min(a.query_length, qpos + 11)
    print("   read seq ctx:", a.query_sequence[s0:s1], " (variant middle)")
bt.close()
