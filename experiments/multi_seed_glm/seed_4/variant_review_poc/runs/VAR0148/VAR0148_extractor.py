#!/usr/bin/env python
"""Modified copy of extract_pileup_features.py for VAR0148.
Changes vs shared script:
  - collect qname, read1/read2 flag, mate info per read
  - detect whether 'alt' reads come from distinct fragment NAMES (mates at same pos
    would double-count; shared script counted distinct alignment ref_start)
  - sequence context +/-10bp around the locus from consensus of REF reads (per sample)
  - neighbor-base scan ±5bp: per-base error/alt counts on all reads, to see a
    mismatch cluster or single-base quality dip
  - forward-strand ref reads' base quality at locus (does alt BQ look abnormal?)
"""
import json, os, sys, statistics as st, collections
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr13", 110954574, "C", "T"
POS0 = POS1 - 1

def collect(bam):
    rows = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            base = bq = end_dist = None
            if qpos is not None and aln.query_sequence is not None:
                base = aln.query_sequence[qpos].upper()
                if aln.query_qualities is not None:
                    bq = int(aln.query_qualities[qpos])
                qlen = aln.query_length or len(aln.query_sequence)
                end_dist = min(qpos, qlen - 1 - qpos)
            rows.append(dict(name=aln.query_name, base=base, bq=bq,
                             mapq=int(aln.mapping_quality), is_rev=aln.is_reverse,
                             r1=aln.is_read1, r2=aln.is_read2, end_dist=end_dist,
                             start=int(aln.reference_start), tlen=int(aln.template_length or 0),
                             mate_pos=int(aln.next_reference_start or -1),
                             mate_rev=bool(aln.mate_is_reverse),
                             dup=aln.is_duplicate, sec=aln.is_secondary, supp=aln.is_supplementary,
                             qcfail=aln.is_qcfail))
    return rows

def fragment_groups(rows):
    prim = [r for r in rows if not (r["sec"] or r["supp"] or r["dup"] or r["qcfail"])]
    by_name = collections.defaultdict(list)
    for r in prim:
        by_name[r["name"]].append(r)
    frags = [{"name": n, "reads": v} for n, v in by_name.items()]
    return prim, frags

def context_from(bam, prim):
    """consensus context +/-10bp from primaries' sequences"""
    seqs = []
    for r in prim:
        pass
    return None

def neighbor_scan(bam, prim_names):
    """per-position +/-5bp counts of REF/ALT/other among primary reads"""
    out = {}
    for p in range(POS1 - 5, POS1 + 6):
        p0 = p - 1
        cnt = collections.Counter()
        bq_alt = []
        for col in bam.pileup(CHROM, p0, p0 + 1, truncate=True, stepper="nofilter",
                              max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
            if col.reference_pos != p0:
                continue
            for pr in col.pileups:
                aln = pr.alignment
                if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                    continue
                qp = pr.query_position
                if qp is None or aln.query_sequence is None:
                    cnt["skip"] += 1; continue
                b = aln.query_sequence[qp].upper()
                cnt[b] += 1
                if p == POS1 and b == ALT and aln.query_qualities is not None:
                    bq_alt.append(int(aln.query_qualities[qp]))
        out[p] = dict(counts=dict(cnt), alt_bq=bq_alt if p == POS1 else None)
    return out

def summarize(tag, bam):
    rows = collect(bam)
    prim, frags = fragment_groups(rows)
    alt_reads = [r for r in prim if r["base"] == ALT]
    ref_reads = [r for r in prim if r["base"] == REF]
    print(f"== {tag} ==")
    print("primary:", len(prim), "ref:", len(ref_reads), "alt:", len(alt_reads))
    names_alt = collections.Counter(r["name"] for r in alt_reads)
    print("alt read qname multiplicity (mates overlapping pos):", dict(names_alt))
    print("alt distinct qnames:", len(names_alt), "distinct ref starts among alt:",
          len({r['start'] for r in alt_reads}))
    # strand + mate index of alt reads
    for r in sorted(alt_reads, key=lambda x: (x["start"])):
        print(f"  ALT {r['name']} strand={'-' if r['is_rev'] else '+'} mateidx={'R1' if r['r1'] else 'R2' if r['r2'] else '?'} "
              f"bq={r['bq']} mq={r['mapq']} enddist={r['end_dist']} start={r['start']} "
              f"tlen={r['tlen']} matepos={r['mate_pos']} materev={r['mate_rev']}")
    # forward-strand ref read quality at locus
    f_q = [r["bq"] for r in ref_reads if not r["is_rev"]]
    r_q = [r["bq"] for r in ref_reads if r["is_rev"]]
    print("FWD ref bq median:", st.median(f_q) if f_q else None, "REV ref bq median:", st.median(r_q) if r_q else None)
    print("FWD ref n:", len(f_q), "REV ref n:", len(r_q))
    ns = neighbor_scan(bam, None)
    print("neighbor +/-5bp (primary, mates overlap NOT merged):")
    for p, d in ns.items():
        c = dict(d["counts"])
        print(f"  {p}: refC/other -> {c}" + (f"  ALT_BQ={d['alt_bq']}" if p == POS1 else ""))
    return rows

bt = bam_access.open_tumor(); rows_t = summarize("TUMOR", bt); bt.close()
bn = bam_access.open_normal(); rows_n = summarize("NORMAL", bn); bn.close()
json.dump({"tumor_rows": [{k: v for k, v in r.items()} for r in rows_t],
           "normal_rows": [{k: v for k, v in r.items()} for r in rows_n]},
          open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/runs/VAR0148/custom_read_dump.json", "w"), indent=1)
