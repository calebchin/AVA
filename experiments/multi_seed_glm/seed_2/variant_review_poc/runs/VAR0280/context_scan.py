#!/usr/bin/env python
"""VAR0280 derived features (fetch-based, transient-error tolerant):
- read-end reference positions of alt vs ref reads (end clustering at same boundary)
- NM / softclip / MQ distribution
- indels within +-10bp of the locus carried by overlapping reads
Blind, read-level only; uses bam_access open_tumor/open_normal."""
import sys, os, json, collections, time
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import pysam
import bam_access

CHROM, POS1, REF, ALT = "chr11", 1690549, "C", "G"
POS0 = POS1 - 1

def fetch_reads(bam, start, end, retries=5):
    last = None
    for a in range(retries):
        try:
            return list(bam.fetch(CHROM, start, end))
        except Exception as e:
            last = e
            time.sleep(5 * (a + 1))
    raise RuntimeError(f"fetch failed after {retries}: {last}")

def scan(name, bam):
    reads = fetch_reads(bam, POS0 - 40, POS0 + 41)
    by_base = collections.defaultdict(list)
    indels_near = collections.Counter()
    for aln in reads:
        if aln.is_secondary or aln.is_supplementary or aln.is_qcfail or aln.is_duplicate:
            continue
        cig = aln.cigartuples
        if cig is None or aln.query_sequence is None:
            continue
        rpos = aln.reference_start
        qpos = 0
        base_here = None
        for op, ln in cig:
            if op == 0:
                if rpos <= POS0 < rpos + ln:
                    qi = qpos + (POS0 - rpos)
                    base_here = aln.query_sequence[qi].upper()
                    bq = aln.query_qualities[qi] if aln.query_qualities is not None else None
                    try:
                        nm = int(aln.get_tag("NM"))
                    except Exception:
                        nm = None
                    enddist = min(qi, (aln.query_length or len(aln.query_sequence)) - 1 - qi)
                    rend = aln.reference_end
                    lpos = POS0 - 8
                    by_base[base_here].append(dict(end=rend, start=aln.reference_start, nm=nm,
                                                   bq=bq, mapq=aln.mapping_quality, enddist=enddist,
                                                   strand="-" if aln.is_reverse else "+"))
                rpos += ln; qpos += ln
            elif op == 1:
                if rpos - 8 <= POS0 <= rpos + 8:
                    indels_near[("I", ln)] += 1
                qpos += ln
            elif op == 2:
                if op == 2 and rpos - 8 <= POS0 <= rpos + ln + 8:
                    indels_near[("D", ln)] += 1
                rpos += ln
            elif op == 4:
                qpos += ln
            elif op in (3,):
                rpos += ln
            else:
                continue
    return dict(sample=name, by_base={b: v for b, v in by_base.items()},
                indels_near={str(f"{k[0]}{k[1]}"): v for k, v in indels_near.items()})

def summarize(res):
    out = {}
    for sample, s in res.items():
        for base, lst in s["by_base"].items():
            ends = collections.Counter(d["end"] for d in lst)
            nms = sorted(d["nm"] for d in lst if d["nm"] is not None)
            mapqs = sorted(d["mapq"] for d in lst)
            out.setdefault(sample, {})[base] = dict(
                n=len(lst), ref_end_positions={str(k): v for k, v in sorted(ends.items())},
                nm_sorted=nms, mapq_sorted=mapqs)
        out[sample + "_indels_near"] = s["indels_near"]
    return out

result = {}
bt = bam_access.open_tumor()
result["tumor"] = scan("tumor", bt); bt.close()
bn = bam_access.open_normal()
result["normal"] = scan("normal", bn); bn.close()

summ = summarize(result)
with open("context_scan.json", "w") as fh:
    json.dump(summ, fh, indent=2)
print(json.dumps(summ, indent=2))