#!/usr/bin/env python
"""Ref-read background comparison for VAR0202 (forward reads especially)."""
import sys, statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr19", 14419592, "G", "T"
pos0 = POS1 - 1

bt = bam_access.open_tumor()
rows = []
for c in bt.pileup(CHROM, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                   max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
    if c.reference_pos != pos0:
        continue
    for pr in list(c.pileups):
        aln = pr.alignment
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
            continue
        qpos = pr.query_position
        if qpos is None or aln.query_sequence is None:
            continue
        qlen = aln.query_length or len(aln.query_sequence)
        try:
            nm = int(aln.get_tag("NM"))
        except KeyError:
            nm = None
        rows.append(dict(
            base=aln.query_sequence[qpos].upper(),
            bq=int(aln.query_qualities[qpos]),
            strand="-" if aln.is_reverse else "+",
            nm=nm,
            d3p=(qlen - 1 - qpos) if not aln.is_reverse else qpos,
            d5p=qpos if not aln.is_reverse else (qlen - 1 - qpos),
            qlen=qlen, start=aln.reference_start,
        ))
bt.close()

alt = [r for r in rows if r["base"] == "T"]
ref = [r for r in rows if r["base"] == "G"]


def summarize(tag, group):
    nms = [r["nm"] for r in group if r["nm"] is not None]
    d3 = [r["d3p"] for r in group]
    print(f"{tag}: n={len(group)} NM med={st.median(nms) if nms else None} mean={round(st.mean(nms),2) if nms else None} "
          f"NM>0: {sum(1 for x in nms if x > 0)}/{len(nms)} d3p med={st.median(d3) if d3 else None} "
          f"d3p<=10: {sum(1 for d in d3 if d <= 10)}/{len(group)} d3p<=30: {sum(1 for d in d3 if d <= 30)}/{len(group)} "
          f"BQ<20: {sum(1 for r in group if r['bq'] < 20)}/{len(group)}")


summarize("REF fwd reads", [r for r in ref if r["strand"] == "+"])
summarize("REF rev reads", [r for r in ref if r["strand"] == "-"])
summarize("ALT reads     ", alt)
print("\nALT read detail (sorted by start): [bq, d3p, d5p, nm, qlen, start]")
for r in sorted(alt, key=lambda x: x["start"]):
    print(" ", r)
print("\nREF fwd reads with d3p<=30 (ascending d3p): [bq, d3p, d5p, nm, start]")
for r in sorted([r for r in ref if r["strand"] == "+" and r["d3p"] <= 30], key=lambda x: x["d3p"]):
    print(" ", r)