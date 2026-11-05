"""Custom local window pileup for VAR0054 (chr10:81559153 C>T).

What I changed vs the shared extractor:
 - I examine a +/-30bp window around the locus, not just the single position.
 - For every overlapping primary read I count mismatches to the REFERENCE within
   the window (not just NM tag) so I can see neighboring error clusters on the
   same reads as the candidate.
 - I report, per window position, fwd/rev counts of each non-ref base, so a
   nearby co-occurring artifact or a real nearby variant is visible.
"""
import pysam

POS = 81559153
REF, ALT = "C", "T"
START, END = POS - 30, POS + 30  # 0-based end


def fetch_reads(bam):
    return [r for r in bam.fetch("chr10", START, END)
            if not (r.is_secondary or r.is_supplementary or r.is_duplicate)]


def ref_base(bam, p):
    return bam.get_reference_sequence().upper()[p]


def window_report(bam, name):
    reads = fetch_reads(bam)
    # No reference FASTA is served; build a per-position consensus from the reads
    # (majority base = proxy for reference) to spot neighboring mismatches.
    counts = {}
    for r in reads:
        seq = r.query_sequence
        for rp, qp in r.get_aligned_pairs():
            if qp is None or rp is None or not (START <= rp < END):
                continue
            counts.setdefault(rp, {}).setdefault(seq[qp].upper(), 0)
            counts[rp][seq[qp].upper()] += 1
    refseq = {p: max(c.items(), key=lambda kv: kv[1])[0] for p, c in counts.items()}
    print(f"=== {name}: {len(reads)} primary reads in window ===")
    per_pos = {}
    for r in reads:
        aligned = r.get_aligned_pairs(matches_only=False)
        seq = r.query_sequence
        qual = r.query_qualities
        qpos = dict((rp, qp) for rp, qp in aligned if qp is not None and rp is not None)
        for p in range(START, END):
            qp = qpos.get(p)
            if qp is None:
                continue
            b = seq[qp].upper()
            if b != refseq[p]:
                entry = per_pos.setdefault(p, {"counts": {}, "reads": []})
                entry["counts"][b] = entry["counts"].get(b, 0) + 1
                nm_other = sum(1 for rp2, qp2 in aligned
                               if qp2 is not None and rp2 is not None and rp2 != p
                               and seq[qp2].upper() != refseq[rp2])
                entry["reads"].append((r.query_name, "+" if not r.is_reverse else "-",
                                       r.mapping_quality, qual[qp], p - (POS - 1), nm_other))
    for p in sorted(per_pos):
        e = per_pos[p]
        tag = " <== CANDIDATE locus" if p == POS - 1 else ""
        print(f"pos {p+1} (1-based): {e['counts']} bq={[rq[3] for rq in e['reads']]} mq={[rq[2] for rq in e['reads']]} strand={[rq[1] for rq in e['reads']]} other_mm_this_read={[rq[5] for rq in e['reads']]}{tag}")
    # alt-read full read detail: mismatches across whole read window + overlap depth of candidate
    print("--- candidate overlap summary ---")
    cov = sum(1 for r in reads if r.get_aligned_pairs() and any(rp == POS - 1 for rp, _ in r.get_aligned_pairs()))
    print(f"reads overlapping candidate base: {cov}")
    for r in reads:
        al = r.get_aligned_pairs()
        qpos = {rp: qp for rp, qp in al if qp is not None and rp is not None}
        if POS - 1 not in qpos:
            continue
        qp = qpos[POS - 1]
        b = r.query_sequence[qp].upper()
        if b == ALT:
            d = r.query_alignment_end if not r.is_reverse else r.query_alignment_start + r.query_alignment_length - r.query_alignment_end
            print(f"{r.query_name} strand={'+' if not r.is_reverse else '-'} mq={r.mapping_quality} "
                  f"bq={r.query_qualities[qp]} nmidist_left={r.query_alignment_start} "
                  f"bp_to_5p={r.query_alignment_start} bp_to_3p={r.query_alignment_length - r.query_alignment_start} "
                  f"alen={r.query_alignment_length}")


import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access
window_report(bam_access.open_tumor(), "TUMOR")
window_report(bam_access.open_normal(), "NORMAL")