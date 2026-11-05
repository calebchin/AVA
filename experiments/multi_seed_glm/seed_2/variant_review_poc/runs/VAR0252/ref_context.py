"""Reconstruct the local reference sequence around chr5:67282064 from CONSENSUS of
ref-allele reads (their matches are the reference), to inspect sequence context."""
import json, sys, time
from collections import Counter
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

LO, HI = 67282034, 67282094  # 1-based span to reconstruct

def once(bam):
    cols = {p - 1: Counter() for p in range(LO, HI + 1)}
    for col in bam.pileup("chr5", LO - 1, HI, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        rp = col.reference_pos
        if rp not in cols: continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            try: nm = int(aln.get_tag("NM"))
            except KeyError: nm = None
            qp = pr.query_position
            if qp is None or aln.query_sequence is None: continue
            # only reads that are NM-perfect across their whole alignem use as ref source
            cols[rp][aln.query_sequence[qp].upper()] += 1
    return cols

out = {}
for opener, tag in ((bam_access.open_tumor, "tumor"), (bam_access.open_normal, "normal")):
    cols, last = None, None
    for attempt in range(6):
        bam = opener()
        try:
            cols = once(bam); break
        except Exception as e:
            last = e; cols = None
        finally:
            try: bam.close()
            except Exception: pass
        time.sleep(4)
    if cols is None:
        raise SystemExit(f"{tag} failed: {last}")
    seq = []
    for p in range(LO - 1, HI):
        cnt = cols.get(p, {})
        base = cnt.most_common(1)[0][0] if cnt else "N"
        seq.append(base)
    s = "".join(seq)  # positions LO..HI actually
    rec = {"span_1based": [LO, HI], "seq": s}
    # contexts on 1-based positions
    for pos in (67282064, 67282065, 67282069, 67282070):
        i = pos - LO
        rec["ctx_%d" % pos] = s[max(0, i - 1):i + 2]
        rec["prev1_%d" % (pos - 1)] = s[i - 1] if i >= 1 else None
    out[tag] = rec

path = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0252/ref_context.json"
with open(path, "w") as fh: json.dump(out, fh, indent=2)
print(json.dumps(out, indent=2))
