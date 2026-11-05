"""Supplementary context check for VAR0067 chr20:18276466 G>C.
Derived locally (my own copy of the extractor's BAM access). Adds:
 1. +/-3 bp pileup context around the locus in tumor and normal (base counts).
 2. Strand-symmetric binomial prob of observing 4/0 alt reads at expected fwd frac 0.5.
 3. Read-length / position context of the 4 alt reads (mid vs end of read).
"""
import sys, json, math
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
import pysam

CHROM, POS, REF, ALT = "chr20", 18276466, "G", "C"
POS0 = POS - 1

def pileup_window(bam, half=3):
    out = {}
    for p in bam.pileup(CHROM, POS0 - half, POS0 + half + 1, truncate=False,
                        stepper="nofilter", min_baseq=0, min_mq=0):
        if not (POS0 - half <= p.reference_pos <= POS0 + half):
            continue
        cnt = {}
        qseqs = p.get_query_sequences()
        for base in qseqs:
            cnt[base] = cnt.get(base, 0) + 1
        out[p.reference_pos + 1] = "".join(f"{b}:{n}" for b, n in sorted(cnt.items(), key=lambda kv: -kv[1]))
    return out

res = {"tumor_window": None, "normal_window": None}

tb = open_tumor()
tb.fetch(until_eof=True)
res["tumor_window"] = pileup_window(tb)
# per-read detail for alt reads at the locus: query start/end so we can compute
# fraction of the read spanned by the variant position
alt_rows = []
tb.reset()
for read in tb.fetch(CHROM, POS0, POS0 + 1):
    if read.is_unmapped or read.is_secondary or read.is_supplementary:
        continue
    seq = read.query_sequence
    if seq is None or read.query_qualities is None:
        continue
    qpos = None
    for qp, rp in read.get_aligned_pairs():
        if rp == POS0:
            qpos = qp
            break
    if qpos is None:
        continue
    base = seq[qpos]
    if base == ALT:
        rlen = read.query_length
        alt_rows.append({
            "qname": read.query_name[:20],
            "strand": "-" if read.is_reverse else "+",
            "read_len": rlen,
            "qpos": qpos,
            "pos_from_left": qpos,
            "pos_from_right": rlen - 1 - qpos,
            "rel_pos": round(qpos / (rlen - 1), 3) if rlen > 1 else None,
            "bq": int(read.query_qualities[qpos]),
            "ref_start": read.reference_start,
            " mate_on_fwd": None,
            "proper_pair": bool(read.is_proper_pair),
            "next_ref_start": read.next_reference_start,
        })
res["tumor_alt_read_positions"] = alt_rows
nb = open_normal()
nb.fetch(until_eof=True)
res["normal_window"] = pileup_window(nb)
# binomial: P(>=4 fwd | n=4, p=0.5)
res["p_one_sided_4fwd"] = 0.5 ** 4  # one-sided P(4 fwd of 4 | true fwd frac 0.5)
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/runs/VAR0067/context_extra.json", "w") as f:
    json.dump(res, f, indent=2)
print(json.dumps(res, indent=2))