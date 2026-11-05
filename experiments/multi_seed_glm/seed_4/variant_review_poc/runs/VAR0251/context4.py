#!/usr/bin/env python
"""Fourth pass for VAR0251: clean background error-rate baseline.
At every REF-T position in a +-40bp window (excluding the candidate site), count
forward reads within 30bp of the 3-prime end with BQ>=30 that show G (the candidate
error class). Also at REF-G positions count T reads (reciprocal class)."""
import json, sys
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

CHROM = "chr9"
SITE0 = 61533648 - 1
REF = "T"
ALT = "G"
WIN = 40

# reference sequence around site recovered from a spanning read (context2)
REFSEQ = "TTTATATGTGTGTGTATAGTTTGTGTGTGCAGTTTACATGTGTGTACTTTGTGTGTGTGGTTTATATGTGTGTATAGTTTTTGTGTGTAGTTTATGAATGTGTACTTTGCGTGGTTTATATGTGCATGTAGTTTGTGTGTGTAGT"
SITE_OFF = 80
assert REFSEQ[SITE_OFF] == REF, REFSEQ[SITE_OFF]

def refbase(pos0):
    off = SITE_OFF + (pos0 - SITE0)
    return REFSEQ[off] if 0 <= off < len(REFSEQ) else None

bam = bam_access.open_tumor()
stats = {"refT": {"T":0,"G":0,"other":0}, "refG": {"G":0,"T":0,"other":0}, "site": {"T":0,"G":0,"other":0}}
per_pos = []
for col in bam.pileup(CHROM, SITE0 - WIN, SITE0 + WIN + 1, stepper="nofilter",
                      max_depth=100000, min_base_quality=0):
    r = col.reference_pos
    rb = refbase(r)
    entry = dict(pos=r + 1, ref=rb, fwd_end_hi={}, n_fwd_end_hi=0, n_rev_end_hi=0)
    for pr in col.pileups:
        aln = pr.alignment
        if aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
            continue
        if pr.query_position is None or aln.query_sequence is None or aln.query_qualities is None:
            continue
        q = pr.query_position
        qlen = aln.query_length or len(aln.query_sequence)
        end_dist = min(q, qlen - 1 - q)
        if not (aln.is_reverse is False and end_dist <= 30 and int(aln.query_qualities[q]) >= 30):
            continue
        b = aln.query_sequence[q].upper()
        entry["n_fwd_end_hi"] += 1
        entry["fwd_end_hi"][b] = entry["fwd_end_hi"].get(b, 0) + 1
        if r == SITE0:
            bucket = "site"
        elif rb == "T":
            bucket = "refT"
        elif rb == "G":
            bucket = "refG"
        else:
            bucket = None
        if bucket:
            key = b if b in ("T", "G") else "other"
            stats[bucket][key] += 1
    per_pos.append(entry)

out = dict(stats=stats,
           per_pos=[{**e, "G_at_refT": e["fwd_end_hi"].get("G", 0) if e["ref"] == "T" else None,
                     "T_at_refG": e["fwd_end_hi"].get("T", 0) if e["ref"] == "G" else None} for e in per_pos])
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/runs/VAR0251/context4.json", "w") as fh:
    json.dump(out, fh, indent=2, default=str)

refT_reads = sum(v for k, v in stats["refT"].items() if k != "other")
print("site (fwd, end<=30, BQ>=30 base counts):", stats["site"])
print("refT positions -- bases:", {k: v for k, v in stats["refT"].items()})
print(f"  -> background G-at-T rate among fwd/end<=30/BQ>=30 reads: "
      f"{stats['refT']['G']}/{stats['refT']['T'] + stats['refT']['G']}")
print("refG positions -- reciprocal T-at-G:", stats["refG"], "other:", stats["refG"]["other"])
# which positions carry the refT G errors
for e in out["per_pos"]:
    if e.get("G_at_refT"):
        print(f"  G-at-refT: pos {e['pos']} ref={e['ref']} G={e['G_at_refT']} of n_fwd_end_hi={e['n_fwd_end_hi']}")