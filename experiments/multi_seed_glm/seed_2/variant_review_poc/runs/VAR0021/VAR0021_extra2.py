"""VAR0021 extra features v2: per-position consensus-based mismatch profile."""
import sys, json
from collections import Counter, defaultdict
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr12", 3563112, "T", "A"
POS0 = POS1 - 1
FLANK = 60

def window_counts(bam):
    # per-position tally of (base) among primary reads
    tally = defaultdict(Counter)
    for col in bam.pileup(CHROM, POS0 - FLANK, POS0 + FLANK + 1, truncate=False, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        rp = col.reference_pos
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            tally[rp][aln.query_sequence[qpos].upper()] += 1
    return tally

def summarize(tag, tally):
    out = {}
    for rp, cnt in sorted(tally.items()):
        tot = sum(cnt.values())
        cons, cn = cnt.most_common(1)[0]
        mism = {b: c for b, c in cnt.items() if b != cons and c >= 2}
        near0 = abs(rp - POS0)
        if mism or near0 <= 2:
            out[rp - POS0] = {"tot": tot, "cons": cons, "mism": {b: c for b, c in mism.items()}}
    return out

report = {}
bt = bam_access.open_tumor()
tt = window_counts(bt); bt.close()
bn = bam_access.open_normal()
nt = window_counts(bn); bn.close()
report["tumor_consensus_profile"] = summarize("tumor", tt)
report["normal_consensus_profile"] = summarize("normal", nt)

# normal: what did that single other base read look like, and does T>C context matter?
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0021/extra_features_v2.json", "w") as fh:
    json.dump(report, fh, indent=2)
for tag in ("tumor_consensus_profile", "normal_consensus_profile"):
    prof = report[tag]
    print(f"== {tag}: positions with non-consensus>=2 reads ==")
    for k, v in prof.items():
        print(f"  rel={k} tot={v['tot']} cons={v['cons']} mism={json.dumps(v['mism'])}")