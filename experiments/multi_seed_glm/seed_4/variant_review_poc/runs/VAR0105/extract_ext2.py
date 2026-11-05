import json, sys
from collections import Counter
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access
import pysam

CHROM, POS1, REF, ALT = "chr5", 65909012, "A", "T"
POS0 = POS1 - 1

def analyze(bam):
    reads = []
    for aln in bam.fetch(CHROM, POS0, POS0 + 1):
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail: continue
        if aln.query_sequence is None: continue
        pairs = aln.get_aligned_pairs(matches_only=False)
        qp_locus = None
        refmap = {}
        for qp, rp in pairs:
            if rp is not None and qp is not None:
                refmap[rp] = qp
                if rp == POS0: qp_locus = qp
        if qp_locus is None: continue
        b = aln.query_sequence[qp_locus].upper()
        # full per-read mismatch list vs ref using NM only -> we can't diff vs ref genome
        # (no fasta). Instead: report CIGAR ops and the read's base string slice around locus
        cigar_ops = aln.cigartuples
        n_indel = sum(1 for op, l in cigar_ops if op in (1, 2))
        ins_len = sum(l for op, l in cigar_ops if op == 1)
        del_len = sum(l for op, l in cigar_ops if op == 2)
        sl = aln.query_sequence[max(0, qp_locus-10): qp_locus+11].upper()
        bq = (aln.query_qualities[max(0, qp_locus-10): qp_locus+11] if aln.query_qualities else None)
        reads.append(dict(name=aln.query_name, strand=aln.is_reverse, base=b,
                          bq=int(aln.query_qualities[qp_locus]) if aln.query_qualities else None,
                          mapq=int(aln.mapping_quality), len=aln.query_length,
                          nm=int(aln.get_tag("NM")) if aln.has_tag("NM") else None,
                          n_indel_ops=n_indel, ins_len=ins_len, del_len=del_len,
                          seq_ctx=sl, bq_ctx=bq))
    return reads

bt = bam_access.open_tumor(); t = analyze(bt); bt.close()
bn = bam_access.open_normal(); n = analyze(bn); bn.close()

alts = [r for r in t if r["base"] == ALT]
refs = [r for r in t if r["base"] == REF]
print("=== TUMOR ALT reads (11bp ctx starting 10bp before locus) ===")
for r in alts:
    print(r["name"], r["strand"], "nm=", r["nm"], "indels=", (r["ins_len"], r["del_len"]),
          "mapq=", r["mapq"], "bqs=", r["bq_ctx"], "seq=", r["seq_ctx"])
print("=== TUMOR REF reads NM dist ===", dict(Counter(r["nm"] for r in refs)))
print("=== TUMOR REF reads with NM>=3 ===", [(r["name"], r["nm"], r["strand"], r["mapq"]) for r in refs if (r["nm"] or 0) >= 3])
print("=== NORMAL reads NM dist ===", dict(Counter(r["nm"] for r in n if r["base"] == REF)))
print("=== NORMAL ctx reads count ===", len(n))
print("normal alt reads:", [(r["name"], r["base"]) for r in n if r["base"] not in (REF,)])
