import sys, json, math
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr5", 67282064, "C", "T"
POS0 = POS1 - 1

out = {}

def profile(bam, name):
    res = {"name": name, "ref_nm": [], "alt_nm": [], "other_mismatch_rows": [], "window_alt": {}, "indels_near": [], "alt_positions_in_read": []}
    for col in bam.pileup(CHROM, POS0 - 60, POS0 + 61, stepper="nofilter", min_baseq=0, min_mq=0):
        rp = col.reference_pos
        if rp != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_unmapped or aln.is_secondary or aln.is_supplementary or aln.is_duplicate:
                continue
            try:
                nm = int(aln.get_tag("NM")) if aln.has_tag("NM") else None
            except Exception:
                nm = None
            qpos = pr.query_position
            if qpos is None:
                continue
            base = aln.query_sequence[qpos]
            bq = aln.query_qualities[qpos]
            if base == ALT:
                res["alt_nm"].append(nm)
                # distance from center of read (read-position bias check)
                rlen = aln.query_length
                res["alt_positions_in_read"].append({"frac": round(qpos / max(rlen,1), 2), "strand": "-" if aln.is_reverse else "+"})
            elif base == REF:
                res["ref_nm"].append(nm)
            else:
                res["other_mismatch_rows"].append({"base": base, "bq": int(bq), "mq": int(aln.mapping_quality), "nm": nm})
    return res

# indel / nearby-mismatch scan +-200bp on tumor reads
def indel_scan(bam, name):
    indels = []
    for col in bam.pileup(CHROM, POS0 - 200, POS0 + 200, stepper="nofilter", min_baseq=0, min_mq=0, truncate=False):
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_unmapped or aln.is_secondary or aln.is_supplementary or aln.is_duplicate:
                continue
            for ind in aln.get_tag("IC") if aln.has_tag("IC") else []:
                pass
        break
    return indels

bt = bam_access.open_tumor()
bn = bam_access.open_normal()

for bam, name in ((bt, "tumor"), (bn, "normal")):
    p = profile(bam, name)
    ref_nm = [n for n in p["ref_nm"] if n is not None]
    alt_nm = [n for n in p["alt_nm"] if n is not None]
    def stats(v):
        v = sorted(v)
        if not v: return None
        return {"n": len(v), "med": (v[len(v)//2] if len(v) % 2 else (v[len(v)//2 - 1] + v[len(v)//2]) / 2), "min": v[0], "max": v[-1]}
    p["ref_nm_stats"] = stats(ref_nm)
    p["alt_nm_stats"] = stats(alt_nm)
    p["n_ref_reads_with_nm_above_10"] = sum(1 for n in ref_nm if n and n > 10)
    a = p["other_mismatch_rows"]
    p["n_other_base"] = len(a)
    # alt allele scan across whole +-200bp window (per-base counts) on filtered reads
    import collections
    counts = collections.Counter()
    for col in bam.pileup(CHROM, POS0 - 200, POS0 + 200, stepper="nofilter", truncate=False):
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_unmapped or aln.is_secondary or aln.is_supplementary or aln.is_duplicate:
                continue
            qpos = pr.query_position
            if qpos is None:
                continue
            b = aln.query_sequence[qpos]
            counts[(col.reference_pos, b)] += 1
    nonref = {f"chr5:{k[0]+1}:{k[1]}": v for k, v in counts.items() if k[1] not in ("C",)}
    p["nonref_counts_window_200"] = {k: v for k, v in sorted(nonref.items()) if v >= 3 or k[0] == POS0}
    del p["ref_nm"]; del p["alt_nm"]; del p["other_mismatch_rows"]
    out[name] = p

print(json.dumps(out, indent=1))

# exact one-sided-ish fisher for strand bias: alt 4/0 vs ref 14/15
from math import comb
n_f, n_r = 18, 15
k = 4
p_strand = sum(comb(n_f, i) for i in range(k, min(n_f, n_r + k) + 1)) / comb(33, 4) * (0) # placeholder