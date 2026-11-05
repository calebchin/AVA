import sys, json, statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

CHROM, POS0, REF, ALT = "chr2", 205905834 - 1, "C", "G"
WIN = 15

out = {}

def run(bam, label):
    nms_at_site = []
    nms_ref_reads = []
    cols = []
    for col in bam.pileup(CHROM, POS0 - WIN, POS0 + WIN + 1, truncate=False, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        p = col.reference_pos
        counts = {}
        tot = 0
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            q = pr.query_position
            if q is None or aln.query_sequence is None:
                continue
            b = aln.query_sequence[q].upper()
            counts[b] = counts.get(b, 0) + 1
            tot += 1
            if p == POS0:
                try:
                    nm = int(aln.get_tag("NM"))
                except KeyError:
                    nm = None
                if nm is not None:
                    if b == REF:
                        nms_ref_reads.append(nm)
                    else:
                        nms_at_site.append((b, nm))
        cols.append(dict(pos=p + 1, tot=tot, counts=counts))
    res = {"nm_site_alt_bases": nms_at_site,
           "nm_ref_reads": dict(n=len(nms_ref_reads),
                                mean=round(st.mean(nms_ref_reads), 2) if nms_ref_reads else None,
                                median=st.median(nms_ref_reads) if nms_ref_reads else None,
                                max=max(nms_ref_reads) if nms_ref_reads else None,
                                dist={v: nms_ref_reads.count(v) for v in sorted(set(nms_ref_reads))})}
    bad = []
    for c in cols:
        t = c["tot"]
        if t >= 20:
            nr = t - c["counts"].get(REF, 0)
            if nr > 0:
                bad.append(dict(pos=c["pos"], tot=t, counts=c["counts"], nonref=nr))
    res["wellcov_cols_with_nonref"] = bad
    return res

tb, nb = bam_access.open_tumor(), bam_access.open_normal()
out["tumor"] = run(tb, "t")
out["normal"] = run(nb, "n")
tb.close(); nb.close()

# fragment overlap: tumor alt read pairs (same qname)
alt_rows = []
tb = bam_access.open_tumor()
for aln in tb.fetch(CHROM, POS0, POS0 + 1):
    if aln.is_secondary or aln.is_supplementary or aln.is_duplicate:
        continue
    qp = None
    for rp, q in aln.get_aligned_pairs(matches_only=True):
        if rp == POS0:
            qp = q
            break
    if qp is None or aln.query_sequence is None:
        continue
    if aln.query_sequence[qp].upper() == ALT:
        alt_rows.append(dict(qname=aln.query_name, read1=aln.is_read1, rev=aln.is_reverse,
                             ref_start=aln.reference_start + 1, mate_ref=aln.next_reference_start + 1,
                             len=aln.query_length, qp=qp))
tb.close()
out["alt_reads"] = alt_rows
out["alt_distinct_qnames"] = len({r["qname"] for r in alt_rows})

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0258/custom_features2.json", "w") as fh:
    json.dump(out, fh, indent=2)

for k in ("tumor", "normal"):
    print(k, "NM ref reads:", out[k]["nm_ref_reads"])
    print(k, "NM of non-ref bases at site:", out[k]["nm_site_alt_bases"])
    print(k, "well-covered cols with nonref:", out[k]["wellcov_cols_with_nonref"])
print("alt reads:", alt_rows)
print("distinct qnames:", out["alt_distinct_qnames"])