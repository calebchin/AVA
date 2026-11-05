"""Debug v5: control comparison — end-distance and NM distributions of REF reads.
Also NM composition of alt reads (is NM=1 exactly the variant base?)."""
import sys, time
from collections import Counter
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

POSL = 158420231

def run(open_fn, nm):
    for attempt in range(20):
        try:
            bam = open_fn()
            reads = list(bam.fetch("chr5", POSL, POSL + 1))
        except Exception as e:
            print(nm, "attempt", attempt, "err", repr(e)[:80]); time.sleep(5); continue
        cover = []
        for r in reads:
            if r.is_secondary or r.is_supplementary or r.is_unmapped or r.is_qcfail or r.is_duplicate:
                continue
            pairs = {refp: q for q, refp in r.get_aligned_pairs(matches_only=True)}
            if POSL not in pairs:
                continue
            cover.append((r, pairs))
        out = {"n_cover": len(cover)}
        for typ in ("ref", "alt"):
            endd = []
            nm_counts = Counter()
            for r, pairs in cover:
                b = r.query_sequence[pairs[POSL]]
                if (typ == "alt") != (b == "C"):
                    continue
                aln_len = r.query_alignment_end - r.query_alignment_start
                d5 = pairs[POSL] - r.query_alignment_start
                # if reverse-strand read, stored seq is ref-forward: 5' in ref terms IS query_alignment_start side
                endd.append(min(d5, aln_len - 1 - d5))
                nm_counts[r.get_tag("NM") if r.has_tag("NM") else None] += 1
            n = len(endd)
            if n:
                lt5 = sum(1 for d in endd if d < 5)
                lt30 = sum(1 for d in endd if d < 30)
                out[typ] = {"n": n, "mean_enddist": round(sum(endd) / n, 1),
                            "median_enddist": sorted(endd)[n // 2],
                            "min": min(endd), "frac_lt5": round(lt5 / n, 3),
                            "frac_lt30": round(lt30 / n, 3), "frac_lt50": round(sum(1 for d in endd if d < 50) / n, 3),
                            "nm_counts": dict(nm_counts)}
            else:
                out[typ] = {"n": 0}
        print(nm, out)
        return

run(bam_access.open_tumor, "TUMOR")
run(bam_access.open_normal, "NORMAL")