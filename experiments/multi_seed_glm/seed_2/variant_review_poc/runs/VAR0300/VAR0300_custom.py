#!/usr/bin/env python
# Custom deep-dive for VAR0300 chr11:70349167 T>A
# Uses the shared read-only helper (bam_access) exactly as documented.
import sys, os, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
import pysam

POS0 = 70349166          # 0-based center (chr11:70349167 1-based)
CHROM = "chr11"
FLANK = 60               # window for local consensus / context
OUT_JSON = os.path.join(os.path.dirname(os.path.abspath(__file__)), "custom_features.json")

def read_base_and_pos(read, pos0):
    """Return (base, bq, offset_in_read, aligned_in_read) for reference pos0."""
    for qpos, rpos in read.get_aligned_pairs(matches_only=True):
        if rpos == pos0:
            return (read.query_sequence[qpos], read.query_qualities[qpos], qpos, read.query_length)
    return None

def local_consensus(bam, name):
    """Consensus of bases at each flank position from reads with MQ>=20, no softclip-overlap quirks."""
    counts = {}
    for r in bam.fetch(CHROM, POS0 - FLANK, POS0 + FLANK + 1):
        if r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_unmapped:
            continue
        if r.mapping_quality < 20:
            continue
        for qpos, rpos in r.get_aligned_pairs(matches_only=True):
            if POS0 - FLANK <= rpos <= POS0 + FLANK:
                counts.setdefault(rpos, collections.Counter())[r.query_sequence[qpos]] += 1
    cons = {}
    for rpos in sorted(counts):
        base, n = counts[rpos].most_common(1)[0]
        cons[rpos] = (base, n)
    return cons, counts

def summarise_sample(name):
    bam = open_tumor() if name == "tumor" else open_normal()
    reads = []
    for r in bam.fetch(CHROM, POS0 - 1, POS0 + 2):
        if r.is_duplicate or r.is_secondary or r.is_supplementary:
            continue
        info = read_base_and_pos(r, POS0)
        if info is None:
            continue
        base, bq, qpos, qlen = info
        reads.append({
            "name": r.query_name, "flag": r.flag, "strand": "-" if r.is_reverse else "+",
            "is_reverse": r.is_reverse, "mate_reverse": r.mate_is_reverse if r.is_paired else None,
            "base": base, "bq": bq, "offset": qpos, "read_len": qlen,
            "mapq": r.mapping_quality, "nm": r.get_tag("NM") if r.has_tag("NM") else None,
            "start": r.reference_start + 1,
            "cigar": r.cigarstring,
            "softclip": r.qstart if r.cigartuples and r.cigartuples[0][0] == 4 else 0,
            "softclip_right": (r.cigartuples[-1][0] == 4 and r.cigartuples[-1][1]) or 0 if r.cigartuples else 0,
            "mate_pos": r.next_reference_start + 1 if r.next_reference_start > 0 else None,
            "mism_at_center": None,
        })
    # For each read, count mismatches vs consensus in the window +/-50, and find nearby
    # non-consensus mismatches besides the center.
    cons, counts = local_consensus(bam, name)
    center_cons = cons.get(POS0, ("?", 0))[0]
    for rd in reads:
        mis = []
        r_iter = bam.fetch(CHROM, max(0, POS0 - 50), POS0 + 50)
        break
    # build per-read mismatch lists second pass
    byname = {rd["name"] + "|" + str(rd["start"]): rd for rd in reads}
    for r in bam.fetch(CHROM, max(0, POS0 - 50), POS0 + 50):
        if r.is_secondary or r.is_supplementary or r.is_unmapped:
            continue
        key = r.query_name + "|" + str(r.reference_start + 1)
        if key not in byname:
            continue
        mism = []
        for qpos, rpos in r.get_aligned_pairs(matches_only=True):
            if POS0 - 50 <= rpos <= POS0 + 50 and rpos in cons:
                cbase = cons[rpos][0]
                if r.query_sequence[qpos] != cbase and cons[rpos][1] >= 10:
                    mism.append((rpos - POS0, r.query_sequence[qpos], read_base_and_pos(r, rpos)[1], rpos == POS0))
        byname[key]["mism_window"] = mism
    return {
        "center_consensus": cons.get(POS0, ("?", 0))[0],
        "n_reads_primary": len(reads),
        "read_len_modal": collections.Counter(rd["read_len"] for rd in reads).most_common(1),
        "reads": reads,
        "locals": [[rpos - POS0, b, n] for rpos, (b, n) in sorted(cons.items())],
    }

def fragment_analysis():
    """Do the mates of the alt-carrying fragments cover the locus, and what do mates show?"""
    bam = open_tumor()
    alt_frags = []
    for r in bam.fetch(CHROM, POS0 - 1, POS0 + 2):
        if r.is_duplicate or r.is_secondary or r.is_supplementary:
            continue
        info = read_base_and_pos(r, POS0)
        if info and info[0] == "A":
            alt_frags.append(r)
    return [{
        "qname": r.query_name, "start": r.reference_start + 1,
        "mate_start": r.next_reference_start + 1 if r.next_reference_start > 0 else None,
        "is_reverse": r.is_reverse, "mate_reverse": r.mate_is_reverse,
        "proper_pair": r.is_proper_pair, "mapq": r.mapping_quality,
        "cigar": r.cigarstring, "seq": r.query_sequence,
        "qual": list(r.query_qualities) if r.query_qualities else None,
        "offset": read_base_and_pos(r, POS0)[2], "read_len": read_base_and_pos(r, POS0)[3],
    } for r in alt_frags]

def basequal_context(name):
    """BQ at the variant position for ref reads broken by offset-in-read, vs read-length distribution."""
    bam = open_tumor() if name == "tumor" else open_normal()
    from collections import defaultdict
    byoff = defaultdict(list)
    for r in bam.fetch(CHROM, POS0 - 1, POS0 + 2):
        if r.is_duplicate or r.is_secondary or r.is_supplementary:
            continue
        info = read_base_and_pos(r, POS0)
        if not info:
            continue
        base, bq, qpos, qlen = info
        byoff[(base)].append((qpos, qlen, bq))
    return {b: {"n": len(v), "offsets": sorted(x[0] for x in v), "mean_bq": sum(x[2] for x in v) / len(v)} for b, v in byoff.items()}

out = {
    "tumor": summarise_sample("tumor"),
    "normal": summarise_sample("normal"),
    "tumor_alt_fragments": fragment_analysis(),
    "bq_by_base_tumor": basequal_context("tumor"),
    "bq_by_base_normal": basequal_context("normal"),
}
with open(OUT_JSON, "w") as f:
    json.dump(out, f, indent=1, default=str)
print("wrote", OUT_JSON)