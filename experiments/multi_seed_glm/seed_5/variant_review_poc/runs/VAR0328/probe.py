#!/usr/bin/env python
# Custom probe for VAR0328 (chr8:137228505 C>T).
# Changes vs shared extractor: reads raw records, builds a local pileup-consensus
# "reference" for a +/-30bp window (no fasta available), and reports per-read
# detail: read length, mate info, fragment starts, window mismatch counts
# (>=BQ20) for ref vs alt reads, and nearby high-quality non-ref observations.
import sys, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
import pysam

CHROM, POS, REF, ALT = "chr8", 137228505, "C", "T"
POS0 = POS - 1
W = 30

def consensus_ref(bam):
    counts = collections.defaultdict(collections.Counter)
    for col in bam.pileup(CHROM, POS0 - W, POS0 + W + 1, truncate=True, stepper="nofilter", min_baseq=0):
        for pr in col.pileups:
            if pr.indel or pr.is_refskip:
                continue
            counts[col.reference_pos][pr.alignment.query_sequence[pr.query_position].upper()] += 1
    return {p: c.most_common(1)[0][0] for p, c in counts.items()}

def audit(bam, label):
    print("=" * 70)
    print(label)
    recs = []
    for r in bam.fetch(CHROM, POS0 - 1, POS0 + 1):
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        if r.reference_start <= POS0 < r.reference_end:
            recs.append(r)
    refmap = consensus_ref(bam)
    print(f"consensus base at site: {refmap.get(POS0)} (expected {REF})")
    def qpos_map(r):
        m = {}
        for q, rr in r.get_aligned_pairs():
            if q is not None and rr is not None:
                m[rr] = q
        return m
    ref_rows, alt_rows, other_rows = [], [], []
    for r in recs:
        seq, qual = r.query_sequence, r.query_qualities
        m = qpos_map(r)
        qpos = m.get(POS0)
        if qpos is None:
            continue
        base = seq[qpos].upper()
        bq = int(qual[qpos])
        mm_hq = sum(1 for rp, qp in m.items()
                    if seq[qp].upper() != refmap.get(rp, "?") and int(qual[qp]) >= 20)
        mm_all = sum(1 for rp, qp in m.items() if seq[qp].upper() != refmap.get(rp, "?"))
        rl = r.query_length
        qname = r.query_name
        row = dict(base=base, bq=bq, mapq=r.mapping_quality, strand="-" if r.is_reverse else "+",
                   read_len=rl, end_dist=min(qpos, rl - 1 - qpos), nm=r.get_tag("NM") if r.has_tag("NM") else None,
                   mm_win_all=mm_all, mm_win_hq=mm_hq, start=r.reference_start,
                   frag=qname.split(".")[0].split(":")[0], mate_unmapped=bool(r.mate_is_unmapped),
                   next_pos=r.next_reference_start, tlen=r.template_length,
                   pair_insert=r.template_length if r.is_proper_pair else None)
        (alt_rows if base == ALT.upper() else other_rows if base != REF.upper() else ref_rows).append(row)
    print(f"n_reads={len(recs)} ref={len(ref_rows)} alt={len(alt_rows)} other={len(other_rows)} "
          f"fwd={sum(1 for r in recs if not r.is_reverse)} rev={sum(1 for r in recs if r.is_reverse)}")
    if ref_rows:
        nms = sorted((r["nm"] or 0) for r in ref_rows)
        mmh = [r["mm_win_hq"] for r in ref_rows]
        bqs = sorted(r["bq"] for r in ref_rows)
        print(f"ref: NM med={nms[len(nms)//2]} max={nms[-1]}; reads with mm_win_hq>=2: {sum(1 for v in mmh if v>=2)}/{len(mmh)}"
              f"; ref baseQ med={bqs[len(bqs)//2]} min={bqs[0]}")
        ends = sorted(r["end_dist"] for r in ref_rows)
        print(f"ref end_dist med={ends[len(ends)//2]} min={ends[0]}")
    print("-- alt / other reads --")
    for row in alt_rows + other_rows:
        print(json.dumps(row))
    frags = collections.Counter(r["frag"] for r in alt_rows)
    print(f"alt fragments: {dict(frags)}")
    stars = collections.Counter(r["next_pos"] for r in alt_rows)
    print(f"alt mate positions: {dict(stars)}")
    return refmap

t = open_tumor(); n = open_normal()
print("--- TUMOR ---")
tm = audit(t, "TUMOR")
print("--- NORMAL ---")
nm = audit(n, "NORMAL")
# nearby variants in window (ref==alt consensus mismatch)
print("--- window consensus-vs-bam-reference note: consensus positions matching expected ref C at site ok ---")