import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
import collections

CHROM, POS, POS0 = "chr1", 181295046, 181295045
REF, ALT = "G", "C"

def pileup_stats(fh):
    alt_reads, ref_nm = [], []
    col = fh.pileup(CHROM, POS0, POS0+1, stepper="nofilter", min_baseq=0, min_mq=0, truncate=True)
    for p in col:
        if p.reference_pos != POS0: continue
        for r in p.pileups:
            a = r.alignment
            if a.is_secondary or a.is_supplementary or a.is_duplicate: continue
            if r.query_position is None: continue
            base = a.query_sequence[r.query_position]
            if base == ALT:
                # find all mismatch positions vs ref for this read
                mism = []
                ref = a.get_reference_sequence()
                for q, rp in a.get_aligned_pairs(matches_only=True):
                    if rp is None or rp >= len(ref): continue
                    if a.query_sequence[q].upper() != ref[rp].upper() and rp >= POS0-2 and rp <= POS0+2:
                        mism.append((rp - POS0, a.query_sequence[q].upper()))
                alt_reads.append({"strand": "-" if a.is_reverse else "+",
                                  "mapq": a.mapping_quality, "qstart": a.query_alignment_start,
                                  "qlen": a.query_length, "mism_near_locus": mism,
                                  "is_proper": a.is_proper_pair})
            elif base == REF:
                nm = a.get_tag("NM") if a.has_tag("NM") else None
                ref_nm.append(nm)
    return alt_reads, ref_nm

res = {}
for name, fh in (("tumor", open_tumor()), ("normal", open_normal())):
    with fh:
        res[name] = pileup_stats(fh)

t_alt, t_ref_nm = res["tumor"]
print("tumor alt reads:", len(t_alt))
print("tumor alt reads w/ exactly one mismatch near locus:", sum(1 for r in t_alt if len(r["mism_near_locus"])==1),
      "mismatch at offset 0:", sum(1 for r in t_alt if r["mism_near_locus"] and r["mism_near_locus"][0][0]==0))
print("tumor ref-read NM dist:", dict(collections.Counter(t_ref_nm)))
print("tumor alt alignment start spread:", sorted(r["qstart"] for r in t_alt))
n_alt, n_ref_nm = res["normal"]
print("normal alt reads:", len(n_alt), "normal ref-read NM dist:", dict(collections.Counter(n_ref_nm)))
