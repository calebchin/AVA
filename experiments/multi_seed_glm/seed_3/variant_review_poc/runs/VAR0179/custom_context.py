import sys, os, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
import bam_access
import pysam

CHROM, POS = "chr8", 2919712  # 1-based
p0 = POS - 1

bt = bam_access.open_tumor()
bn = bam_access.open_normal()

def fetch(bam):
    return list(bam.fetch(CHROM, p0, POS))

def describe(r):
    try: nm = int(r.get_tag("NM"))
    except KeyError: nm = None
    md = r.get_tag("MD") if r.has_tag("MD") else None
    return dict(qname=r.query_name, flag=r.flag, rev=r.is_reverse, mapq=r.mapping_quality,
                start=r.reference_start, cigar=r.cigarstring, nm=nm, md=md,
                qpos=None, base=None, bq=None,
                seq_len=r.query_length, mate_start=r.next_reference_start)

out = {"tumor": [], "normal": []}
for name, bam in (("tumor", bt), ("normal", bn)):
    for r in fetch(bam):
        if r.is_secondary or r.is_supplementary or r.is_duplicate or r.is_qcfail:
            continue
        d = describe(r)
        # find query position of POS
        for qp, rp in r.get_aligned_pairs():
            if rp == p0 and qp is not None:
                d["qpos"] = qp
                d["base"] = r.query_sequence[qp].upper() if r.query_sequence else None
                d["bq"] = int(r.query_qualities[qp]) if r.query_qualities else None
        if d["base"] is not None:
            # local seq context +/-10bp of the read around the position
            s = r.query_sequence
            lo = max(0, d["qpos"] - 10); hi = min(len(s), d["qpos"] + 11)
            d["local_context"] = s[lo:hi]
            # count other mismatches vs MD within the read (rough: NM minus mismatches implied by indels) -- just report MD
        out[name].append(d)

def summarize(name):
    reads = out[name]
    from collections import Counter
    bases = Counter(r["base"] for r in reads)
    nms_ref = sorted(r["nm"] for r in reads if r["base"] == "C" and r["nm"] is not None)
    return dict(n=len(reads), bases=bases, nm_percentiles_ref=nms_ref)

print("TUMOR summary:", summarize("tumor"))
print("NORMAL summary:", summarize("normal"))
print()
print("TUMOR alt reads (T):")
for d in out["tumor"]:
    if d["base"] == "T":
        print(json.dumps(d))
print()
print("TUMOR ref reads (C), mapq<60 or nm>=2, first 25:")
n = 0
for d in out["tumor"]:
    if d["base"] == "C" and n < 25 and (d["nm"] is not None and d["nm"] >= 2 or d["mapq"] < 60):
        print(json.dumps({k: d[k] for k in ("qname","rev","mapq","nm","md","bq","local_context","cigar")}))
        n += 1
print()
print("TUMOR ref reads md mismatch position histogram (first M/D ops from MD):")
from collections import Counter
mmpos = Counter()
for d in out["tumor"]:
    if d["base"] != "C" or not d["md"]:
        continue
    import re
    pos = 0
    for tok in re.findall(r"\d+|[ACGTN]|\^[ACGTN]+", d["md"]):
        if tok.isdigit():
            pos += int(tok)
        elif tok[0] != "^":
            mmpos[pos] += 1
        else:
            pos += len(tok) - 1
print(dict(mmpos.most_common(15)))
print()
# neighborhood pileup +/- 5bp in tumor: any other low-VAF alleles (context only, same locus region)
print("Neighborhood tumor pileup (chr8:%d-%d):" % (p0 - 5, p0 + 6))
import collections
for col in bt.pileup(CHROM, p0 - 5, p0 + 6, stepper="nofilter", max_depth=200000, min_base_quality=0):
    c = collections.Counter()
    for pr in col.pileups:
        if pr.alignment.is_secondary or pr.alignment.is_supplementary or pr.alignment.is_duplicate:
            continue
        qp = pr.query_position
        if qp is None:
            c["del/skip"] += 1
        else:
            c[pr.alignment.query_sequence[qp].upper()] += 1
    print(col.reference_pos + 1, dict(c))