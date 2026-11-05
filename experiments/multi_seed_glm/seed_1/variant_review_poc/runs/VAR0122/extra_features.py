"""Extra read-level views for VAR0122 chr1:175397471 T>A.
Uses bam_access (shared read-only helper) for tumor + normal BAMs.
Changes vs shared extractor: none in place; this is an add-on script.
"""
import sys, os, json, math
from collections import Counter

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr1", 175397471, "T", "A"
POS0 = POS - 1

out = {}

def reads_at(bam):
    return [r for r in bam.fetch(CHROM, POS0, POS0 + 1)]

def base_at(read):
    """(base, bq) at POS, plus distance to nearest read end and position within read."""
    if read.reference_start is None:
        return None
    off = POS0 - read.reference_start
    if off < 0:
        return None
    alen = read.query_alignment_end - read.query_alignment_start
    consumed = 0
    qpos = None
    for qp, refpos in read.get_aligned_pairs(matches_only=True):
        if refpos == POS0:
            qpos = qp
            break
    if qpos is None:
        return ("-", None)
    b = read.query_sequence[qpos]
    q = read.query_qualities[qpos] if read.query_qualities else None
    end_dist = min(off, alen - 1 - off)
    return (b, q, end_dist, off, read.query_name)

for name, opener in (("tumor", open_tumor), ("normal", open_normal)):
    bam = opener()
    reads = reads_at(bam)
    rec = []
    for r in reads:
        if r.is_unmapped or r.is_secondary or r.is_supplementary:
            continue
        got = base_at(r)
        if not got or got[0] == "-":
            continue
        b, q, end_dist, off, qname = got
        rec.append(dict(qname=qname, base=b, bq=q, mapq=r.mapping_quality,
                        strand="+" if not r.is_reverse else "-",
                        end_dist=end_dist, off_in_read=off,
                        nm=r.get_tag("NM") if r.has_tag("NM") else None,
                        start=r.reference_start,
                        duplicate=r.is_duplicate,
                        mate_start=r.next_reference_start))
    out[name] = dict(recs=rec, total=len(reads))
    bam.close()

# ---- normal: profile the non-ref reads ("other" bases) ----
n_recs = [x for x in out["normal"]["recs"] if x["base"] != REF]
out["normal_nonref"] = n_recs
out["normal_base_counts"] = Counter(x["base"] for x in out["normal"]["recs"])
t_recs = out["tumor"]["recs"]
out["tumor_base_counts"] = Counter(x["base"] for x in t_recs)

# ---- tumor alt reads: distinct fragment names vs distinct fragment starts ----
alt = [x for x in t_recs if x["base"] == ALT]
out["tumor_alt_reads"] = alt
out["tumor_alt_names"] = sorted(set(x["qname"] for x in alt))
out["tumor_alt_starts"] = sorted(set(x["start"] for x in alt))
out["tumor_alt_mate_starts"] = sorted(set(x["mate_start"] for x in alt))
# do any two alt reads share a fragment (qname)?
c = Counter(x["qname"] for x in alt)
out["tumor_alt_qname_multiplicity"] = {k: v for k, v in c.items() if v > 1}

# ---- local context sequence (from reads themselves, at +-10) ----
def context_window(bam, w=10):
    bam = bam if hasattr(bam, "fetch") else None
    return None

tb = open_tumor()
seqs = []
for r in tb.fetch(CHROM, POS0 - 5, POS0 + 6):
    if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_reverse:
        continue
    # rebuild consensus of ref-supporting reads: get base at each position
    pass
tb.close()

# local sequence via a pileup over window using one well-placed read
def local_seq(bam, w=15):
    best = None
    for r in bam.fetch(CHROM, POS0 - w, POS0 + w + 1):
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_reverse or r.is_duplicate:
            continue
        if r.reference_start <= POS0 - w and r.reference_end is not None and r.reference_end >= POS0 + w + 1:
            if best is None or r.query_alignment_length > len(best.get("seq", "")):
                sub = r.query_sequence[r.get_reference_positions().index(POS0 - w):
                                       r.get_reference_positions().index(POS0 + w) + 1]
                best = {"seq": sub, "cigar": r.cigarstring}
    return best

tn = open_tumor()
out["tumor_local_seq_refread"] = local_seq(tn)
tn.close()

nn = open_normal()
out["normal_local_seq_refread"] = local_seq(nn)
nn.close()

# ---- ref-read NM distribution in tumor (background mismatch burden) ----
ref_nm = [x["nm"] for x in t_recs if x["base"] == REF and x["nm"] is not None]
alt_nm = [x["nm"] for x in alt if x["nm"] is not None]
def dist(v):
    c = Counter(v)
    return {str(k): v2 for k, v2 in sorted(c.items())}
out["tumor_ref_nm_dist"] = dist(ref_nm)
out["tumor_alt_nm_dist"] = dist(alt_nm)

# ---- strand x start-position structure of alt reads (is the fwd strand support just read-end noise?) ----
out["alt_strand_by_end_dist"] = [
    {"strand": x["strand"], "end_dist": x["end_dist"], "bq": x["bq"], "off_in_read": x["off_in_read"],
     "start": x["start"], "qname": x["qname"][:20]} for x in alt]

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0122/extra_features.json", "w") as f:
    json.dump(out, f, indent=2, default=str)

print(json.dumps({k: out[k] for k in
    ["normal_base_counts", "tumor_base_counts", "normal_nonref",
     "tumor_alt_names", "tumor_alt_starts", "tumor_alt_mate_starts",
     "tumor_alt_qname_multiplicity", "tumor_ref_nm_dist", "tumor_alt_nm_dist",
     "tumor_local_seq_refread", "normal_local_seq_refread", "alt_strand_by_end_dist"]},
    indent=2, default=str))