"""Final checks: (1) locus-wide mismatch status of ref reads at our variant
(MD on ref reads, NM distribution); (2) template/fragment identity of the 4 alt reads (TLEN/mate)."""
import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor
import collections, statistics

POS0 = 17903637

def main():
    f = open_tumor()
    ref_nms = []
    ref_has_3631 = 0
    alt_tlen = []
    for pread in f.pileup("chr17", POS0, POS0 + 1, truncate=True, stepper="nofilter", min_base_quality=0):
        if pread.reference_pos != POS0:
            continue
        for r in pread.pileups:
            a = r.alignment
            if a.is_secondary or a.is_supplementary or a.is_unmapped:
                continue
            if r.is_del or r.is_refskip:
                continue
            qp = r.query_position
            if qp is None:
                continue
            tags = dict(a.get_tags())
            nm = tags.get("NM")
            md = tags.get("MD", "")
            if a.query_sequence[qp] == "G":
                alt_tlen.append((a.query_name, a.is_reverse, a.template_length,
                                 a.mate_reference_start if hasattr(a, "mate_reference_start") else a.next_reference_start,
                                 a.is_read1))
            else:
                ref_nms.append(nm)
                # MD parse below
                found = False
                import re
                pos = a.reference_start
                for m in re.finditer(r"(\d+)|([ACGTN])", md):
                    g = m.group(0)
                    if g.isdigit():
                        pos += int(g)
                    else:
                        if pos == 17903630:
                            found = True
                        pos += 1
                if found:
                    ref_has_3631 += 1
    print("ref NM dist:", dict(collections.Counter(ref_nms)), "median", statistics.median(ref_nms))
    print("ref reads with mismatch at 0-based 17903630 (1-based 17903631):", ref_has_3631, "of", len(ref_nms))
    for t in sorted(alt_tlen):
        print("alt frag:", t)
    t0 = [t[2] for t in alt_tlen]
    print("alt TLENs:", t0)

main()