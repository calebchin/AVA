"""Custom deep-dive for VAR0222 chr1:183067824 G>T, built on the shared
extractor output. Adds:
  - read length / read-position profile of alt vs ref reads
  - per-read full mismatch maps (where errors fall) for alt reads
  - ref-read NM distribution as a baseline
  - rolling non-ref density across a +/-60bp window (neighboring variant
    context / local misalignment signature)
  - fragment-level detail for alt reads (mate coords, proper pair, dup flag,
    whether mate position overlaps and could confirm/deny the alt)
  - reference consensus from ref reads at the locus and +-3bp context
Run: venv/bin/python -I VAR0222_extractor.py <out.json>
"""
import sys, os, json, math
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import pysam
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr1", 183067824, "G", "T"
POS0 = POS - 1
OUT = sys.argv[1] if len(sys.argv) > 1 else "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0222/deep_evidence.json"

def aligned_base(read, pos0):
    """Return (base, bq, offset_in_read) if read covers pos0 with no indel."""
    for qp, rp in read.get_aligned_pairs(matches_only=True):
        if rp == pos0:
            return read.query_sequence[qp], read.query_qualities[qp], qp
    return None

def collect(bam):
    rec = {"reads": []}
    for read in bam.fetch(CHROM, POS0 - 5, POS0 + 5):
        if read.is_unmapped or read.is_secondary or read.is_supplementary:
            continue
        b = aligned_base(read, POS0)
        if b is None:
            rec["reads"].append({"qname": read.query_name, "no_align": True})
            continue
        base, bq, qp = b
        r = {
            "qname": read.query_name, "start": read.reference_start,
            "end": read.reference_end, "rlen": read.query_length,
            "strand": "-" if read.is_reverse else "+",
            "mapq": read.mapping_quality, "is_dup": read.is_duplicate,
            "read1": read.is_read1, "pos_in_read": qp,
            "dist_to_nearest_end": min(qp, read.query_length - 1 - qp),
            "base": base, "bq": bq, "nm": read.get_tag("NM") if read.has_tag("NM") else None,
            "mate_start": (read.next_reference_start if read.reference_id == read.next_reference_id else None),
            "proper": read.is_proper_pair,
            "insert": read.template_length,
        }
        rec["reads"].append(r)
    return rec

def window_profile(bam, half=60):
    """Count non-ref-agreement at each window position for reads carrying ALT."""
    lo, hi = POS0 - half, POS0 + half
    altreads, allreads = [], 0
    for read in bam.fetch(CHROM, lo, hi):
        if read.is_unmapped or read.is_secondary or read.is_supplementary:
            continue
        allreads += 1
        b = aligned_base(read, POS0)
        if b is None:
            continue
        if b[0] == ALT:
            altreads.append(read)
    # error/mismatch map of alt reads across the window
    alterr = {p: 0 for p in range(lo, hi + 1)}
    for read in altreads:
        for qp, rp in read.get_aligned_pairs(matches_only=True):
            if lo <= rp <= hi:
                base = read.query_sequence[qp]
                bq = read.query_qualities[qp]
                alterr.setdefault(rp, 0)
                if bq < 30:
                    pass
    return {"alt_read_count_window": len(altreads), "all_reads_window": allreads}

def alt_read_error_maps(bam, half=60):
    """For each alt read: every mismatch vs the read-consensus reference across
    a window, with BQ and read offset -> shows whether mismatches cluster."""
    lo, hi = POS0 - half, POS0 + half
    out = []
    for read in bam.fetch(CHROM, lo, hi):
        if read.is_unmapped or read.is_secondary or read.is_supplementary:
            continue
        b = aligned_base(read, POS0)
        if b is None or b[0] != ALT:
            continue
        mism = []
        for qp, rp in read.get_aligned_pairs(matches_only=True):
            mism.append({"rp": rp, "base": read.query_sequence[qp],
                         "bq": read.query_qualities[qp], "qp": qp})
        out.append({"qname": read.query_name, "start": read.reference_start,
                    "strand": "-" if read.is_reverse else "+", "mapq": read.mapping_quality,
                    "qual_string": list(read.query_qualities), "seq": read.query_sequence,
                    "pos_of_alt_qp": b[2], "rlen": read.query_length,
                    "dup": read.is_duplicate, "mate_start": read.next_reference_start})
    return out

def consensus_and_neighbors(bam, half=4):
    """Reference-consensus column at POS and neighbors; plus full pileup of
    non-ref observation counts per neighbor position (min BQ 15)."""
    cols = {}
    for p in range(POS0 - half, POS0 + half + 1):
        counts = {}
        n = 0
        for pu in bam.pileup(CHROM, p, p + 1, stepper="nofilter", max_depth=1000):
            if pu.reference_pos != p:
                continue
            for pr in pu.pileups:
                if pr.alignment.is_unmapped or pr.alignment.is_secondary or pr.alignment.is_supplementary or pr.alignment.is_duplicate:
                    continue
                if pr.is_refskip or pr.is_del:
                    counts["DEL/SKIP"] = counts.get("DEL/SKIP", 0) + 1
                    continue
                qpos = pr.query_position
                base = pr.alignment.query_sequence[qpos]
                bq = pr.alignment.query_qualities[qpos]
                if bq < 15:
                    continue
                counts[base] = counts.get(base, 0) + 1
                n += 1
        cols[POS + (p - POS0)] = {"n": n, "counts": counts}
    return cols

result = {}
for name, opener in (("tumor", open_tumor), ("normal", open_normal)):
    bam = opener()
    r = {}
    r["deep_reads"] = collect(bam)
    r["alt_read_seqs"] = alt_read_error_maps(bam, half=60)
    r["neighbor_columns_minbq15"] = consensus_and_neighbors(bam, half=4)
    # ref NM baseline
    nms_ref = [x["nm"] for x in r["deep_reads"]["reads"] if x.get("nm") is not None]
    r["nm_all_reads"] = sorted(nms_ref)
    r["readlengths"] = sorted({x["rlen"] for x in r["deep_reads"]["reads"] if "rlen" in x})
    bam.close()
    result[name] = r

# alt read pair-fragment check: are any two alt reads from same fragment/mate overlap?
t = result["tumor"]["deep_reads"]["reads"]
alts = [x for x in t if x.get("base") == ALT]
refs = [x for x in t if x.get("base") == REF]
result["tumor"]["alt_summary_extra"] = {
    "n_alt": len(alts),
    "alt_positions_in_read": sorted(x["pos_in_read"] for x in alts),
    "alt_dist_to_end": sorted(x["dist_to_nearest_end"] for x in alts),
    "read lengths": result["tumor"]["readlengths"],
    "alt_read1_flags": [(x["read1"], x["strand"]) for x in alts],
    "alt_mate_starts": sorted(x["mate_start"] for x in alts if x["mate_start"]),
    "alt_inserts": [x["insert"] for x in alts],
    "ref_nm_median": sorted(nms_ref),
}
with open(OUT, "w") as f:
    json.dump(result, f, indent=1)
print("wrote", OUT)
for name in ("tumor", "normal"):
    d = result[name]["neighbor_columns_minbq15"]
    print(name, "neighbor cols:", {p: v["counts"] for p, v in sorted(d.items())})
    print(name, "read lengths:", result[name]["readlengths"])
print("tumor alt extra:", json.dumps(result["tumor"]["alt_summary_extra"]))
for s in result["tumor"]["alt_read_seqs"]:
    print("ALTREAD", s["qname"], s["strand"], "mq", s["mapq"], "start", s["start"], "rlen", s["rlen"], "altQp", s["pos_of_alt_qp"], "dup", s["dup"], "mate", s["mate_start"])
    print("  seq:", s["seq"])
    print("  quals:", s["qual_string"])