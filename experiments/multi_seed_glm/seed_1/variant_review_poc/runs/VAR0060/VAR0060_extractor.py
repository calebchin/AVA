"""VAR0060 additional evidence: copied-and-extended view around chr15:37614558 T>A.

Derived from/alongside extract_pileup_features.py (shared, unmodified). Adds:
  - ref-read NM stats at the locus (to compare against alt-read NM)
  - window +/-15bp: per-position non-ref counts in tumor and normal (error context)
  - per-alt-read: read positions of ALL mismatches on that read relative to this
    site, to see whether the alt base sits in a cluster of mismatches
  - mate info for alt reads
  - consensus (majority) base around the site from these reads, and alt reads'
    other mismatched bases
Run with: venv/bin/python -I VAR0060_extractor.py
"""
import json, os, sys, collections

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import pysam
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr15", 37614558, "T", "A"
POS0 = POS - 1
OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0060/extra_evidence.json"

def _comp(b):
    return {"A": "T", "T": "A", "C": "G", "G": "C", "N": "N"}.get(b.upper(), "N")


def reads_at(bam, chrom, pos0, pos1):
    return [r for r in bam.fetch(chrom, pos0, pos1) if not r.is_duplicate and r.mapping_quality >= 1]

def _observed_base_and_bq(read, pos0):
    """Return (base in ref orientation, bq) of `read` at reference pos0, or None."""
    q = read.query_sequence
    qual = read.query_qualities
    for pair in read.get_aligned_pairs():
        qp, rp = pair
        if rp == pos0:
            # NOTE: in this BAM the stored SEQ is reference-orientation for
            # reverse-strand reads too (verified: un-complemented bases agree with
            # the reference allele at 47/50 tumor reads; complementing breaks it).
            b = q[qp]
            bq = int(qual[qp]) if qual is not None else None
            return b, bq
    return None


def base_counts(reads, pos0):
    c = collections.Counter()
    strand = collections.Counter()
    for r in reads:
        obs = _observed_base_and_bq(r, pos0)
        if obs is None:
            continue
        b, _ = obs
        c[b] += 1
        strand["-" if r.is_reverse else "+"] += 1
    return c, strand

def read_base_qual(reads, pos0, base_wanted):
    bqs = []
    for r in reads:
        obs = _observed_base_and_bq(r, pos0)
        if obs and obs[0] == base_wanted and obs[1] is not None:
            bqs.append(obs[1])
    return bqs

bam_t = open_tumor()
bam_n = open_normal()

res = {"locus": f"{CHROM}:{POS} {REF}>{ALT}"}

# Per-position window context (exclude the target pos; target handled separately)
win = 15
for sample, bam in (("tumor", bam_t), ("normal", bam_n)):
    allreads = [r for r in bam.fetch(CHROM, POS0 - win, POS0 + win + 1)
                if not r.is_duplicate and not r.is_secondary and not r.is_supplementary
                and r.mapping_quality >= 1]
    per_pos = []
    for p in range(POS0 - win, POS0 + win + 1):
        c, strand = base_counts(allreads, p)
        tot = sum(c.values())
        if tot == 0:
            per_pos.append({"pos": p + 1, "depth": 0})
            continue
        ref_b = REF if p == POS0 else None
        top = c.most_common()
        entry = {"pos": p + 1, "depth": tot,
                 "counts": {b: n for b, n in top}}
        # fraction of bases that are NOT the site-majority
        majority = top[0][0]
        minor = sum(n for b, n in top if b != majority)
        entry["majority"] = majority
        entry["minor_count"] = minor
        entry["minor_frac"] = round(minor / tot, 3)
        per_pos.append(entry)
    res[sample] = {"window": per_pos}

# Target-position detail per sample
for sample, bam in (("tumor", bam_t), ("normal", bam_n)):
    reads = reads_at(bam, CHROM, POS0, POS0 + 1)
    reads = [r for r in reads if not r.is_secondary and not r.is_supplementary]
    c, strand = base_counts(reads, POS0)
    entry = {"depth": sum(c.values()), "counts": dict(c)}
    # NM of ref-supporting vs alt-supporting reads
    for label, b in (("ref", REF), ("alt", ALT)):
        supp = []
        for r in reads:
            obs = _observed_base_and_bq(r, POS0)
            if obs and obs[0] == b:
                supp.append({"qname": r.query_name, "strand": "-" if r.is_reverse else "+",
                             "mapq": r.mapping_quality,
                             "bq": obs[1],
                             "nm": r.get_tag("NM") if r.has_tag("NM") else None,
                             "start": r.reference_start + 1,
                             "mate_pos": (r.next_reference_start + 1) if r.is_paired else None,
                             "end": r.reference_end,
                             "read_len": r.query_length,
                             "indel_in_cigar": ("I" in r.cigarstring or "D" in r.cigarstring) if r.cigarstring else False})
            if obs is None:
                # read aligned over the site? should not happen for ref/alt callers
                pass
        entry[label + "_reads"] = supp
        nms = [x["nm"] for x in supp if x["nm"] is not None]
        if nms:
            entry[label + "_nm_stats"] = {"n": len(nms), "min": min(nms), "max": max(nms),
                                          "mean": round(sum(nms) / len(nms), 2)}
    res.setdefault(sample, {}).update({f"target_{k}": v for k, v in entry.items()})

# For the 3 alt (tumor) reads: list ALL bases (with quality) within +/-30bp of the target
# on that read, flagging positions where the base disagrees with the window-majority base.
bam_t2 = open_tumor()
alt_reads = res["tumor"]["target_alt_reads"]
detail = []
for ar in alt_reads:
    for r in bam_t2.fetch(CHROM, POS0 - 200, POS0 + 200):
        if r.query_name == ar["qname"] and r.reference_start + 1 == ar["start"] and r.is_reverse == (ar["strand"] == "-"):
            mm = []
            n_mismatch = 0
            for pair in r.get_aligned_pairs():
                qp, rp = pair
                if rp is None or not (POS0 - 30 <= rp <= POS0 + 30):
                    continue
                b = r.query_sequence[qp]
                # majority at this position from the tumor window scan
                maj = None
                for pe in res["tumor"]["window"]:
                    if pe["pos"] == rp + 1:
                        maj = pe.get("majority")
                        break
                is_mm = (b != maj) if maj else None
                if is_mm:
                    n_mismatch += 1
                mm.append({"refpos": rp + 1, "observed": b, "majority": maj,
                           "mismatch": is_mm,
                           "bq": int(r.query_qualities[qp]) if r.query_qualities is not None else None,
                           "dist_to_target": rp - POS0})
            detail.append({"qname": ar["qname"], "mismatches_in_30bp": n_mismatch,
                           "target_mismatch": any((m["refpos"] == POS) and m["mismatch"] for m in mm),
                           "nearby_bases_30bp": mm})
            break
res["tumor"]["alt_read_mismatch_context"] = detail

with open(OUT, "w") as f:
    json.dump(res, f, indent=1)
print("wrote", OUT)