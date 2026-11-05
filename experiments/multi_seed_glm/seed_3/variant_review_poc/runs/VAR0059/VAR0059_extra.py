"""VAR0059 extra read-level views (modified copy; base = extract_pileup_features.py).
Adds: ref-read NM baseline, mates of alt fragments, alt-read mismatch positions,
local context reads, read2/overlapping-pair check, alt-position offset within reads.
Reads alignment data only, via bam_access.
"""
import sys, os, json, statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
import pysam
import bam_access

CHROM, POS, REF, ALT = "chr11", 63614859, "C", "A"  # 1-based
POS0 = POS - 1  # 0-based

out = {}

def nm(r):
    t = r.get_tag("NM") if r.has_tag("NM") else None
    return t

def base_at(r, pos0):
    if r.reference_start is None:
        return None
    if not (r.reference_start <= pos0 < r.reference_end):
        return None
    for qpos, refpos in r.get_aligned_pairs():
        if refpos == pos0:
            if qpos is None:
                return "DEL"
            return r.query_sequence[qpos]
    return None

# ---- tumor: alt reads in detail ----
bt = bam_access.open_tumor()
alts = []
ref_nms = []
all_bases = {"A": 0, "C": 0, "G": 0, "T": 0}
for r in bt.fetch(CHROM, POS0 - 1, POS0 + 1):
    if r.is_secondary or r.is_supplementary or r.is_duplicate or r.is_unmapped:
        continue
    b = base_at(r, POS0)
    if b in all_bases:
        all_bases[b] += 1
    if b == ALT:
        alts.append(r)
    else:
        ref_nms.append(nm(r))

out["tumor_base_counts_primary_non dup"] = all_bases
out["tumor_ref_nm"] = {"n": len(ref_nms), "mean": sum(ref_nms) / len(ref_nms),
                       "median": st.median(ref_nms), "max": max(ref_nms) if ref_nms else None,
                       "pct_ge3": 100.0 * sum(1 for x in ref_nms if x >= 3) / len(ref_nms)}

# alt read detail: strand, offset in read, mate info, mismatches positions
alt_detail = []
for r in alts:
    qpos = None
    for p, rp in r.get_aligned_pairs():
        if rp == POS0:
            qpos = p
    offset = qpos
    rl = r.query_length
    detail = {
        "qname": r.query_name, "strand": "-" if r.is_reverse else "+",
        "start": r.reference_start, "cigar": r.cigarstring,
        "mapq": r.mapping_quality, "nm": nm(r),
        "bq_at_pos": r.query_qualities[qpos] if qpos is not None else None,
        "pos_from_start": offset, "pos_from_end": rl - 1 - offset if offset is not None else None,
        "readlen": rl,
        "is_read1": r.is_read1,
        "mate_chr": r.next_reference_id, "mate_start": r.next_reference_start,
        "mate_same_locus": (r.next_reference_start is not None and abs((r.next_reference_start) - POS0) < 150),
    }
    # mismatch positions on this read
    mm = []
    for qp, rp in r.get_aligned_pairs():
        if qp is not None and rp is not None:
            qb = r.query_sequence[qp]
            try:
                refb = bt.get_reference_sequence or None
            except Exception:
                refb = None
            mm.append((rp, qb))  # ref base resolved below via pileup proxy
    detail["aligned_query_positions_near"] = [(rp, r.query_sequence[qp]) for qp, rp in r.get_aligned_pairs() if qp is not None and rp is not None and abs(rp - POS0) <= 5]
    alt_detail.append(detail)
out["tumor_alt_detail"] = alt_detail

# overlapping read check: if the mate of an alt fragment also covers the locus, what does it call?
out["mate_support"] = []
for r in alts:
    if r.next_reference_id is None or r.next_reference_id < 0:
        continue
    mate_start = r.next_reference_start
    # mate covers locus if its aligned span includes POS0
    qname = r.query_name
    is_r1 = r.is_read1
    for m in bt.fetch(CHROM, POS0, POS0 + 1):
        if m.query_name == qname and m.is_read2 == is_r1 and not (m.is_secondary or m.is_supplementary):
            b = base_at(m, POS0)
            out["mate_support"].append({"qname": qname, "mate_base": b,
                                        "mate_mapq": m.mapping_quality,
                                        "mate_span": [m.reference_start, m.reference_end]})
    if r.is_proper_pair and mate_start is not None:
        pass

# ---- normal at same window for depth comparison of fragments ----
bn = bam_access.open_normal()
n_alt = 0
n_tot = 0
for r in bn.fetch(CHROM, POS0, POS0 + 1):
    if r.is_secondary or r.is_supplementary or r.is_duplicate or r.is_unmapped:
        continue
    n_tot += 1
    if base_at(r, POS0) == ALT:
        n_alt += 1
out["normal"] = {"primary_alt": n_alt, "primary_total": n_tot}

# ---- local context: counts of each base at pos +/- 3 in tumor ----
ctx = {}
for dp in range(-3, 4):
    p0 = POS0 + dp
    c = {"A": 0, "C": 0, "G": 0, "T": 0}
    for r in bt.fetch(CHROM, p0, p0 + 1):
        if r.is_secondary or r.is_supplementary or r.is_duplicate or r.is_unmapped:
            continue
        b = base_at(r, p0)
        if b in c:
            c[b] += 1
    ctx[POS + dp] = c
out["tumor_context_counts_minus3_to_plus3"] = ctx

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/runs/VAR0059/extra_features.json", "w") as f:
    json.dump(out, f, indent=2, default=str)
print(json.dumps(out, indent=2, default=str))