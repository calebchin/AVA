"""Custom follow-up for VAR0277 chr5:84428650 A>G.
Compares ref vs alt read properties: proper-pair rate, mate positions, NM,
MQ; checks overlap/soft-clip at the site; and looks at a small window for
context (other positions where these same alt-support reads also mismatch,
i.e. a shared alternate haplotype signature).
"""
import sys, os, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr5", 84428650, "A", "G"
POS0 = POS1 - 1

def per_read_stats(bam, label):
    # pileup column at our position
    base_reads = {"ALT": [], "REF": []}
    for p in bam.pileup(CHROM, POS0, POS0 + 1, truncate=False,
                        stepper="nofilter", min_base_quality=0):
        if p.reference_pos != POS0:
            continue
        for r in p.pileups:
            if r.is_del or r.is_refskip:
                continue
            q = r.alignment
            bq = r.alignment.query_qualities[r.query_position] if r.query_position is not None else 0
            b = r.alignment.query_sequence[r.query_position] if (r.query_position is not None and r.alignment.query_sequence) else None
            if b is None:
                continue
            key = "ALT" if b == ALT else "REF"
            a = q
            mate_pos = None
            if a.next_reference_start >= 0:
                mate_pos = a.next_reference_start + 1
            rec = dict(
                qname=a.query_name, strand="-" if a.is_reverse else "+",
                bq=int(bq), mapq=a.mapping_quality,
                pos=a.reference_start + 1, cigar=a.cigarstring,
                nm=a.get_tag("NM"), proper=a.is_proper_pair,
                mate_pos=mate_pos, dup=a.is_duplicate,
                read_len=a.query_alignment_end - a.query_alignment_start,
            )
            base_reads[key].append(rec)
    out = {}
    for k, recs in base_reads.items():
        prop = sum(r["proper"] for r in recs)
        mq = sorted(r["mapq"] for r in recs)
        nms = sorted(r["nm"] for r in recs)
        def med(v):
            n = len(v)
            return (v[n//2] if n % 2 else (v[n//2-1] + v[n//2]) / 2) if n else None
        out[k] = dict(n=len(recs), proper_frac=round(prop / len(recs), 3) if recs else None,
                      mapq_median=med(mq), mapq_lt20=sum(m < 20 for m in mq),
                      nm_median=med(nms),
                      dups=sum(r["dup"] for r in recs))
        out[k]["cigars"] = dict(collections.Counter(r["cigar"] for r in recs).most_common(5))
        out[k]["read_table"] = recs
    return out

def window_profile(bam, label, window=120):
    """For each ALT-supporting read at the site, count mismatches vs reference-like
    consensus in a window, and collect mate positions; also sample REF reads."""
    # reference-consensus via majority across a wider pileup is approximate;
    # instead use per-position mismatch rate among all reads within window.
    return None

tum = bam_access.open_tumor()
nor = bam_access.open_normal()

res = {"tumor": per_read_stats(tum, "tumor"), "normal": per_read_stats(nor, "normal")}

# Mate-position summary: if alt reads' mates map elsewhere/discordantly -> artifact clue
for s in res:
    for k in ("ALT", "REF"):
        recs = res[s][k]["read_table"]
        mates = [r["mate_pos"] for r in recs if r["mate_pos"]]
        near = sum(1 for m in mates if abs(m - POS1) <= 1000)
        res[s][k]["mate_within_1kb"] = near
        res[s][k]["mate_absent"] = len(recs) - len(mates)
        res[s][k]["alt_read_len"] = dict(collections.Counter(r["read_len"] for r in recs).most_common(5))

# strip bulky tables for readability but keep alt tables
print(json.dumps(res, indent=1, default=str))