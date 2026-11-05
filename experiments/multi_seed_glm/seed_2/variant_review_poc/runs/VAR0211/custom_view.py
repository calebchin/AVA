# Custom analysis for VAR0211 chr3:131680246 A>T — runs only in this agent's workdir.
import sys, os, json, statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access
import pysam

CHROM, POS1, REF, ALT = "chr3", 131680246, "A", "T"
POS0 = POS1 - 1

def collect(bam):
    out = []
    for col in bam.pileup(CHROM, POS0, POS0+1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0: continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            rec = dict(name=aln.query_name, is_rev=aln.is_reverse, mapq=aln.mapping_quality,
                       ref_start=aln.reference_start, ref_end=aln.reference_end,
                       len=aln.query_length, dup=aln.is_duplicate,
                       sec=aln.is_secondary, supp=aln.is_supplementary,
                       mate_start=None, mate_rev=None)
            try:
                rec["mate_start"] = aln.next_reference_start
                rec["mate_rev"] = aln.is_reverse ^ bool(aln.mate_is_reverse)  # FR config
            except Exception: pass
            if qpos is not None:
                rec["base"] = aln.query_sequence[qpos].upper()
                rec["bq"] = int(aln.query_qualities[qpos]) if aln.query_qualities else None
                rec["qpos"] = qpos
                rec["end_dist"] = min(qpos, aln.query_length-1-qpos)
            try: rec["nm"] = int(aln.get_tag("NM"))
            except KeyError: rec["nm"] = None
            out.append(rec)
    return out

def mm_positions(bam, aln, target_qpos):
    """positions of mismatches vs ref (read coords) using MD-tag via with_seq."""
    pairs = aln.get_aligned_pairs(with_seq=True)
    if not pairs or all(p[2] is None for p in pairs): return None
    qpos_list = []
    for qpos, refpos, r in pairs:
        if qpos is None or refpos is None or r is None: continue
        q = aln.query_sequence[qpos].upper()
        if r.upper() != q:
            qpos_list.append((qpos, q, r.upper()))
    return qpos_list

tu = bam_access.open_tumor(); no = bam_access.open_normal()
t_reads = collect(tu); n_reads = collect(no)

res = {}
# --- fragment structure of alt reads ---
t_alt = [r for r in t_reads if r.get("base")==ALT and not (r["dup"] or r["sec"] or r["supp"])]
t_ref = [r for r in t_reads if r.get("base")==REF and not (r["dup"] or r["sec"] or r["supp"])]
res["alt_read_names"] = [(r["name"], r["is_rev"], r["ref_start"], r["mate_start"], r["qpos"], r["end_dist"], r["nm"], r["bq"], r["mapq"]) for r in t_alt]
names = [r["name"] for r in t_alt]
res["alt_distinct_qnames"] = len(set(names))
# fragment = qname; count fragments and whether both mates present
frags = {}
for r in t_alt: frags.setdefault(r["name"], []).append(r)
res["alt_fragments"] = {k: [(v["is_rev"], v["ref_start"], v["qpos"], v["end_dist"]) for v in vs] for k, vs in frags.items()}

# ref NM stats
res["ref_nm"] = dict(n=len(t_ref), mean=round(float(st.mean([r["nm"] for r in t_ref if r["nm"] is not None])),3) if t_ref else None,
                     median=st.median([r["nm"] for r in t_ref if r["nm"] is not None]) if t_ref else None,
                     dist={} )
from collections import Counter
res["ref_nm"]["dist"] = dict(Counter(r["nm"] for r in t_ref))
res["alt_nm_dist"] = dict(Counter(r["nm"] for r in t_alt))

# mismatch positions relative to qpos of the alt base, and near-end mismatch counts
mm_rel, near_end_mm = [], []
for col in tu.pileup(CHROM, POS0, POS0+1, truncate=True, stepper="nofilter", max_depth=1_000_000, min_base_quality=0):
    if col.reference_pos != POS0: continue
    for pr in col.pileups:
        aln = pr.alignment
        if aln.is_duplicate or aln.is_secondary or aln.is_supplementary: continue
        if pr.query_position is None: continue
        if aln.query_sequence[pr.query_position].upper() != ALT: continue
        # mismatches at a window relative to alt position: need per-base comparison
        qq = pr.query_position
        qlen = aln.query_length
        mm = mm_positions(tu, aln, qq)
        res.setdefault("alt_mismatch_qpos", {})[aln.query_name + ("_R" if aln.is_reverse else "_F")] = dict(
            qlen=qlen, alt_qpos=qq, mismatch_qpos=mm,
            d_from_alt=[abs(m[0]-qq) for m in mm if m[0] != qq])
print(json.dumps(res, indent=2, default=str))
tu.close(); no.close()
