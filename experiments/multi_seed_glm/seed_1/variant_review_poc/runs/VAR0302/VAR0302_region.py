"""Region-messiness check for VAR0302 (chr7:140125683 C>G).
- local reference context +/-12bp (inferred from ref reads)
- indels within +/-15bp of the site on any spanning read (tumor/normal)
- mismatch burden near site on ref reads (is this a globally messy region?)
"""
import sys, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

POS0 = 140125682  # 0-based
FLANK = 15

def check(sample, fh):
    reads = [r for r in fh.fetch("chr7", POS0, POS0 + 1)
             if not (r.is_secondary or r.is_supplementary or r.is_duplicate or r.is_unmapped)]
    indel_reads = 0
    ref_mm_near = []
    context = collections.Counter()
    nms = []
    for rd in reads:
        gpos = set(rd.get_reference_positions())
        if POS0 not in gpos:
            continue
        qp = rd.get_reference_positions().index(POS0)
        nms.append(rd.get_tag("NM") if rd.has_tag("NM") else None)
        # context from forward-strand read (sequence is reference-forward orientation)
        seq = rd.query_sequence
        if not rd.is_reverse and qp >= 8 and qp + 8 < len(seq):
            context[seq[qp - 8:qp] + "[" + seq[qp] + "]" + seq[qp + 1:qp + 9]] += 1
        # indels within FLANK of site
        has_indel = False
        for p, q in rd.get_aligned_pairs(matches_only=False, with_seq=False):
            if p is None or q is None:
                if p is not None and abs(p - POS0) <= FLANK:
                    has_indel = True
                if q is not None:  # insertion: ref pos = previous anchor; approximate
                    pass
        # insertions: anchor ref pos within FLANK
        prev_ref = None
        for p, q in rd.get_aligned_pairs(matches_only=False, with_seq=False):
            if p is not None:
                prev_ref = p
            elif prev_ref is not None and abs(prev_ref - POS0) <= FLANK:
                has_indel = True
        if has_indel:
            indel_reads += 1
        # other mismatches near site on ref reads
        if rd.query_sequence[qp] != "G":
            mm = 0
            for p, q, s in rd.get_aligned_pairs(with_seq=True):
                if p is None or q is None:
                    continue
                if abs(p - POS0) > FLANK:
                    continue
                if s.upper() != rd.query_sequence[q].upper():
                    mm += 1
            ref_mm_near.append(mm)
    out = {
        "sample": sample,
        "n_spanning": len(reads),
        "reads_with_indel_within15bp": indel_reads,
        "mean_flank_mismatch_per_ref_read": round(sum(ref_mm_near) / max(1, len(ref_mm_near)), 3),
        "ref_reads_with_any_flank_mismatch": sum(1 for m in ref_mm_near if m > 0),
        "nm_median_ref": sorted([n for n in nms if n is not None])[len(nms)//2] if nms else None,
        "local_context_8bp": context.most_common(4),
    }
    return out

result = {}
for name, opener in (("tumor", open_tumor), ("normal", open_normal)):
    fh = opener()
    result[name] = check(name, fh)
    fh.close()
print(json.dumps(result, indent=2))
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0302/region_check.json", "w") as f:
    json.dump(result, f, indent=2)