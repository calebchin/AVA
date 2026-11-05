import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
import pysam, json

CHROM, POS, REF, ALT = "chr6", 152157933 - 1, "G", "T"  # 0-based POS
readlen_span = 0

def walk(sam, label):
    info = []
    for r in sam.pileup(CHROM, POS, POS + 1, stepper="nofilter", max_depth=1000):
        for pu in r.pileups:
            aln = pu.alignment
            if pu.is_del or pu.is_refskip:
                continue
            base = aln.query_sequence[pu.query_position] if pu.query_position is not None else None
            info.append({
                "qname": aln.query_name,
                "flag": aln.flag,
                "base": base,
                "bq": aln.query_qualities[pu.query_position],
                "mq": aln.mapping_quality,
                "pos_in_read": pu.query_position + 1,
                "read_len": aln.query_length,
                "start": aln.reference_start + 1,
                "mate_start": aln.next_reference_start + 1 if aln.next_reference_start >= 0 else None,
                "is_proper": aln.is_proper_pair,
                "nm": aln.get_tag("NM") if aln.has_tag("NM") else None,
                "cigar": aln.cigarstring,
                "mismatches_vs_ref": [aln.query_sequence[i] for i in range(aln.query_length) if i != pu.query_position]  # placeholder
            })
    return info

tumor = walk(open_tumor(), "tumor")
t_alt = [d for d in tumor if d["base"] == ALT]
t_ref = [d for d in tumor if d["base"] == REF]
print("TUMOR depth:", len(tumor), "alt:", len(t_alt), "ref:", len(t_ref), "other:", len(tumor) - len(t_alt) - len(t_ref))
out = {"tumor_depth": len(tumor), "t_alt": t_alt}
if t_alt:
    a = t_alt[0]
    # find the mate of the alt read (same qname, other mate fragment)
    mates = [d for d in tumor if d["qname"] == a["qname"] and d["start"] != a["start"]]
    for m in mates:
        m2 = dict(m); m2.pop("mismatches_vs_ref", None)
        print("MATE of alt read:", m2)
        out["mate_of_alt"] = m2
    # count actual mismatches vs reference across the alt read
    for sam, lab in ((open_tumor(), "tumor"),):
        pass
    # get full read and count mismatches vs reference
    reads = open_tumor().fetch(CHROM, POS, POS + 1)
    for r in reads:
        if r.reference_start + 1 == a["start"] and r.query_name == a["qname"]:
            refseq = r.get_reference_sequence()
            q = r.query_sequence
            mm = sum(1 for i, j in enumerate(r.get_aligned_pairs(matches_only=True)) if i >= 0)
            diffs = 0; diffpos = []
            for qp, rp in r.get_aligned_pairs(matches_only=True):
                if rp is None or qp is None: continue
                rc = refseq[rp - r.reference_start].upper() if rp - r.reference_start < len(refseq) else None
                qc = q[qp].upper()
                if rc and qc and rc != qc:
                    diffs += 1
                    diffpos.append((rp + 1, rc + ">" + qc, r.query_qualities[qp]))
            print("ALT READ full: len=%d mismatches=%d diff_details=%s" % (r.query_length, diffs, diffpos))
            out["alt_read_mismatch_detail"] = {"read_len": r.query_length, "n_diff": diffs,
                                               "diffs": [{"pos": p, "ch": c, "bq": b} for p, c, b in diffpos]}
            # distance of variant from both read ends
            for qp, rp in r.get_aligned_pairs(matches_only=True):
                if rp == POS:
                    print("variant at query pos %d of read len %d; dist_left=%d dist_right=%d" % (qp, r.query_length, qp, r.query_length - qp - 1))
                    out["alt_read_end_dists"] = {"from_left": qp, "from_right": r.query_length - qp - 1}

# neighbor-context: check nearby positions for other non-reference bases in the alt read (error cluster?)
n = open_normal().fetch(CHROM, POS, POS + 1)
print("NORMAL coverage check done in main extractor (alt=0/49).")

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0194/custom_check.json", "w") as f:
    json.dump(out, f, indent=2)