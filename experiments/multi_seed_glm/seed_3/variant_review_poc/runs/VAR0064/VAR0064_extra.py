import sys, statistics, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr1", 13372097, "C", "T"
P0 = POS - 1  # 0-based

def summarize(name, fh):
    print(f"== {name} ==")
    reads = [r for r in fh.fetch(CHROM, P0 - 120, POS + 120)]
    ref_alt_reads = collections.defaultdict(list)
    # per-read info at the locus
    for r in reads:
        if r.is_duplicate or r.is_secondary or r.is_supplementary: continue
        pos_in_read = None
        # find alignment of POS within read via get_aligned_pairs
        for qpos, rpos in r.get_aligned_pairs():
            if rpos == P0:
                pos_in_read = qpos
                break
        if pos_in_read is None: continue  # deletion/skip at site
        try:
            base = r.seq[pos_in_read]
        except Exception:
            continue
        bq = r.query_qualities[pos_in_read] if r.query_qualities else None
        ref_alt_reads[base].append(dict(name=r.query_name, mq=r.mapping_quality, bq=bq,
                                        nm=r.get_tag("NM") if r.has_tag("NM") else -1,
                                        nm_len=r.query_alignment_length,
                                        end_dist=min(pos_in_read, len(r.seq)-1-pos_in_read),
                                        cig=r.cigarstring,
                                        start=r.reference_start, strand="+" if not r.is_reverse else "-"))
    print("ref-allele counts (ex dup/2nd/supp):", {k: len(v) for k, v in ref_alt_reads.items()})
    for base, lst in ref_alt_reads.items():
        nms = [d["nm"]/max(1,d["nm_len"]) for d in lst]
        mqs = [d["mq"] for d in lst]
        eds = [d["end_dist"] for d in lst]
        print(f"  base={base} n={len(lst)} NM/len(med)={statistics.median(nms):.3f} MQ(med)={statistics.median(mqs):.1f} end_dist(med)={statistics.median(eds):.1f}")
        # NM distribution
        print("   per-read NM/len:", [round(d['nm']/max(1,d['nm_len']),3) for d in lst])
    # alt reads: count of C>T mismatches elsewhere? check read sequences around: are alt reads' other bases divergent cluster-wise
    # fragment start positions
    for base in ("T",):
        lst = ref_alt_reads.get(base, [])
        starts = sorted(d["start"] for d in lst)
        print(f"  alt fragment starts: {starts}")
        print("  alt end_dist all:", sorted(d["end_dist"] for d in lst))
        print("  alt strand:", [d["strand"] for d in lst])
    # nearby low-frequency non-ref at ref reads: co-mismatched positions within ±10bp among alt reads?
    # simple: for alt reads, collect other mismatch positions (vs reference of pileup majority) within 100bp
    # build majority consensus from ref reads
    base_counts = collections.defaultdict(collections.Counter)
    for r in reads:
        if r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_unmapped: continue
        for qpos, rpos in r.get_aligned_pairs():
            if rpos is None or qpos is None: continue
            b = r.seq[qpos]
            base_counts[rpos][b] += 1
    # alt-read vs ref-read mismatch profile
    alt_lst = ref_alt_reads.get("T", [])
    ref_lst = ref_alt_reads.get(REF, [])
    def mm_positions(lst, base):
        out = collections.Counter()
        for d in lst:
            pass
        return out
    # For each read group, count distinct positions where read base != consensus majority
    consensus = {}
    for rpos, cnt in base_counts.items():
        consensus[rpos] = cnt.most_common(1)[0][0]
    def mm_profile(reads_by_name_base, base_key):
        prof = collections.Counter()
        for d in reads_by_name_base:
            # find that read again
            pass
        return None
    # direct: map base -> list of reads; recompute mismatches per listed read
    reads_by = {}
    for r in reads:
        reads_by[(r.query_name, r.reference_start, "+" if not r.is_reverse else "-")] = r
    profiles = collections.defaultdict(collections.Counter)
    for label, lst, bkey in (("ALT", alt_lst, "T"), ("REF", ref_lst, REF)):
        for d in lst:
            r = reads_by.get((d["name"], d["start"], d["strand"]))
            if r is None: continue
            for qpos, rpos in r.get_aligned_pairs():
                if rpos is None or qpos is None: continue
                b = r.seq[qpos]
                if b != consensus.get(rpos) and rpos != P0:
                    profiles[label][rpos - P0] += 1
        print(f"  {label} co-mismatch profile (top rel-positions): {profiles[label].most_common(12)}  n_positions={len(profiles[label])}")
    # read lengths
    print("  read lengths sample:", [len(r.seq) for r in reads[:5]])

summarize("TUMOR", open_tumor())
summarize("NORMAL", open_normal())
