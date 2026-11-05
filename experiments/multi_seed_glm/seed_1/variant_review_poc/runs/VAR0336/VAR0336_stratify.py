#!/usr/bin/env python
"""VAR0336: stratify alt vs ref reads by MQ; NM/softclip/mate behaviour of the
high-MQ alt subset; NM of ref reads that share the 61025187 stack."""
import sys, statistics as st
from collections import Counter
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS0, REF, ALT = "chr7", 61025277, "G", "A"


def sc_len(a):
    return sum(l for op, l in (a.cigartuples or []) if op == 4)


def grab(bam):
    out = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            a = pr.alignment
            q = pr.query_position
            if q is None or a.query_sequence is None:
                continue
            try:
                nm = int(a.get_tag("NM"))
            except KeyError:
                nm = None
            mate_near = (a.next_reference_name == CHROM and
                         a.next_reference_id >= 0 and
                         abs(int(a.next_reference_start) - POS0) <= 1000)
            out.append(dict(base=a.query_sequence[q].upper(), mq=int(a.mapping_quality),
                            nm=nm, sc=sc_len(a), rev=bool(a.is_reverse),
                            start=int(a.reference_start), qpos=q,
                            qlen=a.query_length or len(a.query_sequence),
                            proper=bool(a.is_proper_pair), mate_near=mate_near))
    return out


bt, bn = bam_access.open_tumor(), bam_access.open_normal()
t, n = grab(bt), grab(bn)
bt.close(); bn.close()


def stats(g, tag):
    if not g:
        print(f"{tag}: n=0")
        return
    nms = [r["nm"] for r in g if r["nm"] is not None]
    print(f"{tag}: n={len(g)} mq_med={st.median([r['mq'] for r in g])} "
          f"nm_med={st.median(nms) if nms else None} nm_min={min(nms) if nms else None} "
          f"sc_mean={round(st.mean([r['sc'] for r in g]),1)} sc>0={sum(1 for r in g if r['sc']>0)} "
          f"proper%={round(100*sum(1 for r in g if r['proper'])/len(g))} "
          f"mate_near%={round(100*sum(1 for r in g if r['mate_near'])/len(g))} "
          f"qpos_frac_med={round(st.median([(r['qpos'] + 1) / r['qlen'] for r in g]),2)}")


ta = [r for r in t if r["base"] == ALT]
tr = [r for r in t if r["base"] == REF]
na = [r for r in n if r["base"] == ALT]
nr = [r for r in n if r["base"] == REF]

print("== TUMOR ==")
stats(tr, "REF all")
stats([r for r in tr if r["mq"] < 30], "REF mq<30")
stats(ta, "ALT all")
stats([r for r in ta if r["mq"] >= 30], "ALT mq>=30")
stats([r for r in ta if r["mq"] < 30], "ALT mq<30")
print("ALT mq>=30 detail:")
for r in sorted([r for r in ta if r["mq"] >= 30], key=lambda r: -r["mq"]):
    print(f"  mq={r['mq']} nm={r['nm']} sc={r['sc']} rev={r['rev']} start={r['start']} "
          f"proper={r['proper']} mate_near={r['mate_near']} qpos_frac={round((r['qpos']+1)/r['qlen'],2)}")
high = [r for r in ta if r["mq"] >= 30 and r["nm"] is not None]
print(f"ALT mq>=30: nm>=3 count = {sum(1 for r in high if r['nm']>=3)}/{len(high)}")

print("\n== NORMAL ==")
stats(nr, "REF all")
stats(na, "ALT all")
stats([r for r in na if r["mq"] >= 30], "ALT mq>=30")

print("\n== TUMOR ref reads in the 61025187 start-stack ==")
stack_ref = [r for r in tr if r["start"] == 61025187]
stats(stack_ref, "REF start=61025187")
print("  their MQ/NM:", Counter((r["mq"], r["nm"]) for r in stack_ref).most_common(12))
print("  of those, how many have nm>=3:", sum(1 for r in stack_ref if r["nm"] is not None and r["nm"] >= 3), "/", len(stack_ref))

# what fraction of the whole site's reads have NM>=3?
print("\nNM>=3 rates: tumor_ref", round(100 * sum(1 for r in tr if (r['nm'] or 0) >= 3) / len(tr)),
      "tumor_alt", round(100 * sum(1 for r in ta if (r['nm'] or 0) >= 3) / len(ta)), "%")
print("sc>0 rates: tumor_ref", round(100 * sum(1 for r in tr if r['sc'] > 0) / len(tr)),
      "tumor_alt", round(100 * sum(1 for r in ta if r['sc'] > 0) / len(ta)), "%")
print("proper rates: tumor_ref", round(100 * sum(1 for r in tr if r['proper']) / len(tr)),
      "tumor_alt", round(100 * sum(1 for r in ta if r['proper']) / len(ta)), "%")
print("mate_near rates: tumor_ref", round(100 * sum(1 for r in tr if r['mate_near']) / len(tr)),
      "tumor_alt", round(100 * sum(1 for r in ta if r['mate_near']) / len(ta)), "%")