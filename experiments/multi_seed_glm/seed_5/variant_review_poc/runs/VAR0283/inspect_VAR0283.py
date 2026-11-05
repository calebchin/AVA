#!/usr/bin/env python3
# Custom deep-dive for VAR0283 chr19:42482665 C>T
# Adds: per-read detail incl. qnames/flags/read-position of alt base and other mismatches,
# overlapping-mates check, positional BQ comparison of alt reads vs ref reads at same
# read-offset, local window context (other variant-like bases nearby).
import sys, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access
import pysam

CHROM, POS1, REF, ALT = "chr19", 42482665, "C", "T"
POS0 = POS1 - 1

bt = bam_access.open_tumor()
bn = bam_access.open_normal()

def dump_sample(bam, label):
    print("=" * 30, label, "=" * 30)
    alt_rows, ref_rows = [], []
    window_counts = collections.Counter()
    enddist_hist = collections.Counter()
    for r in bam.fetch(CHROM, POS0 - 30, POS0 + 31):
        if r.is_unmapped or r.is_secondary or r.is_supplementary:
            continue
        seq = r.query_sequence
        qa = r.query_alignment_start
        qual = r.query_qualities
        # position of the variant base in read
        rp = r.get_aligned_pairs(matches_only=False)
        idx_map = {}
        for qpos, rpos in rp:
            if rpos is not None and qpos is not None:
                idx_map[rpos] = qpos
        qpos_var = idx_map.get(POS0)
        base = seq[qpos_var] if qpos_var is not None else "?"
        bq = qual[qpos_var] if qpos_var is not None else -1
        read_len_aln = r.query_alignment_end - r.query_alignment_start
        end_dist = None
        if qpos_var is not None:
            end_dist = min(qpos_var - qa, r.query_alignment_end - 1 - qpos_var)
        row = dict(
            qname=r.query_name, flag=r.flag, strand="-" if r.is_reverse else "+",
            dup=r.is_duplicate, mapq=r.mapping_quality, start=r.reference_start,
            end=r.reference_end, mate_start=r.next_reference_start,
            proper=r.is_proper_pair, read1=not r.is_read2, read2=r.is_read2,
            cigar=r.cigarstring, base=base, bq=int(bq) if qpos_var is not None else None,
            qpos_var=qpos_var, end_dist=end_dist, aln_len=read_len_aln,
            nm=r.get_tag("NM") if r.has_tag("NM") else None,
        )
        # other mismatches in the read around this base (window +/-30):
        for rpos, qpos in idx_map.items():
            if abs(rpos - POS0) <= 30 and qpos is not None:
                b = seq[qpos]
                if rpos != POS0:
                    window_counts[(rpos - POS0, b, "alt" if base == ALT else "ref")] += 1
        if base == ALT:
            alt_rows.append(row)
        elif base == REF and qpos_var is not None:
            ref_rows.append(row)
        if end_dist is not None:
            enddist_hist[end_dist] += 1
    print("ALT reads:")
    for row in alt_rows:
        print(json.dumps(row))
    print("n_alt:", len(alt_rows))
    # read-offset histogram of the variant base among ref reads (where does the site sit in reads generally)
    print("end-dist histogram (all reads covering site):", dict(sorted(enddist_hist.items())))
    # ref reads with same-ish end_dist, their BQ at that offset:
    near = [x for x in ref_rows if x["end_dist"] is not None and x["end_dist"] <= 8]
    print("ref reads with end_dist<=8:", len(near), "their bq:", [x["bq"] for x in near])
    print("ref bq overall median:", sorted(x["bq"] for x in ref_rows)[len(ref_rows)//2] if ref_rows else None)
    # duplicate flags among ref reads / total
    print("dup among all covering:", sum(1 for x in alt_rows + ref_rows if x["dup"]), "/", len(alt_rows) + len(ref_rows))
    print("aln_len distribution (all covering):", dict(sorted(collections.Counter(x["aln_len"] for x in alt_rows + ref_rows).items())))
    print("read2 fraction of alt:", sum(1 for x in alt_rows if x["read2"]), "/", len(alt_rows))
    print("read2 fraction of ref:", sum(1 for x in ref_rows if x["read2"]), "/", len(ref_rows))
    # window mismatch context: counts of non-ref bases near site
    print("window non-ref mismatch events (offset,base,carrier):", dict(sorted(window_counts.items())))

dump_sample(bt, "TUMOR")
dump_sample(bn, "NORMAL")

# reference base confirm + local consensus for both samples
import collections as _c
def pileup_bases(bam):
    cnt = _c.Counter()
    for p in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, min_base_quality=0, stepper="nofilter"):
        if p.reference_pos == POS0:
            for pr in p.pileups:
                if pr.is_del or pr.is_refskip:
                    continue
                cnt[pr.alignment.query_sequence[pr.query_position]] += 1
    return dict(cnt)
print("TUMOR base counts:", pileup_bases(bt))
print("NORMAL base counts:", pileup_bases(bn))