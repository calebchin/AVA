import sys, os, json, statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access
import pysam

CHROM, POS0, REF, ALT = "chr2", 205905834 - 1, "C", "G"
WIN = 15  # flankingbp each side

out = {}

def window_profile(bam, label):
    res = {}
    # per-column mismatch profile in window
    cols = []
    for col in bam.pileup(CHROM, POS0 - WIN, POS0 + WIN + 1, truncate=False, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        p = col.reference_pos
        n = {"A": 0, "C": 0, "G": 0, "T": 0, "N": 0}
        tot = 0
        nms = []
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            q = pr.query_position
            if q is None or aln.query_sequence is None:
                continue
            b = aln.query_sequence[q].upper()
            n[b] = n.get(b, 0) + 1
            tot += 1
            if p == POS0:
                try:
                    nms.append(int(aln.get_tag("NM")))
                except KeyError:
                    pass
        cols.append(dict(pos=p + 1, total=tot, counts=n,
                         nonref=tot - n.get(REF, 0), alt=n.get(ALT, 0)))
    res["window_cols"] = cols
    at = [c for c in cols if c["pos"] == POS0 + 1][0]
    res["site"] = at
    res["site_nm"] = dict(n=len(nms), median=st.median(nms) if nms else None,
                          mean=round(st.mean(nms), 2) if nms else None)
    return res

tb = bam_access.open_tumor()
nb = bam_access.open_normal()
out["tumor"] = window_profile(tb, "tumor")
out["normal"] = window_profile(nb, "normal")

# mate / overlap check on tumor alt reads: fetch reads spanning site
alts = []
for aln in tb.fetch(CHROM, POS0, POS0 + 1):
    if aln.is_secondary or aln.is_supplementary or aln.is_duplicate:
        continue
    seq = aln.query_sequence
    refpos = aln.reference_start
    # find query pos for POS0 via pairs
    qp = None
    for op, l in aln.cigartuples or []:
        if op in (0, 7, 8):
            if refpos <= POS0 < refpos + l:
                qp = qaccum = POS0 - refpos + (qp if False else 0)
                # recompute below
            refpos += l
        elif op in (1, 4):
            pass
        elif op == 2:
            pass
        else:
            pass
    # simpler: use get_aligned_pairs
    qp = None
    for rp, q in aln.get_aligned_pairs(matches_only=True):
        if rp == POS0:
            qp = q
            break
    if qp is not None and seq is not None:
        base = seq[qp].upper()
        if base == ALT:
            alts.append(dict(
                qname=aln.query_name,
                mate_ref=aln.next_reference_start + 1,
                flag=aln.flag,
                is_read1=aln.is_read1,
                mate_reverse=aln.mate_is_reverse,
                ref_start=aln.reference_start + 1,
                cigar=aln.cigarstring,
                length=aln.query_length,
                qp=qp,
            ))
out["tumor_alt_reads_detail"] = alts
tb.close(); nb.close()

# fragment analysis: do any alt reads share query name (mate pair) -> single molecule
names = [a["qname"] for a in alts]
out["alt_read_distinct_qnames"] = len(set(names))
out["alt_read_qnames"] = names

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0258/custom_features.json", "w") as fh:
    json.dump(out, fh, indent=2)

# concise print: window columns with any nonref
print("TUMOR site:", out["tumor"]["site"], "NM:", out["tumor"]["site_nm"])
print("NORMAL site:", out["normal"]["site"], "NM:", out["normal"]["site_nm"])
print("TUMOR window cols with nonref>0:")
for c in out["tumor"]["window_cols"]:
    if c["nonref"] > 0:
        print("  ", c["pos"], "tot", c["total"], c["counts"], "nonref", c["nonref"])
print("NORMAL window cols with nonref>0:")
for c in out["normal"]["window_cols"]:
    if c["nonref"] > 0:
        print("  ", c["pos"], "tot", c["total"], c["counts"], "nonref", c["nonref"])
print("alt reads detail:")
for a in alts:
    print("  ", a)
print("distinct qnames:", out["alt_read_distinct_qnames"])