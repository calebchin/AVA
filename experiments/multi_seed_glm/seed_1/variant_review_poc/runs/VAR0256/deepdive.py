import sys, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr7", 157746350, "A", "C"
pos0 = POS - 1

def analyze(bam, name):
    print(f"== {name} ==")
    lengths = []
    # first pass: read lengths around locus
    recs = []
    for r in bam.fetch(CHROM, pos0-60, pos0+60):
        if r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_unmapped:
            continue
        if r.reference_start is None: continue
        start, end = r.reference_start, r.reference_end
        if end is None or not (start <= pos0 < end): continue
        seq = r.query_sequence
        quals = r.query_qualities
        # query index of pos0 via aligned pairs
        aps = r.get_aligned_pairs(matches_only=False)
        qpos = None
        for q, ref in aps:
            if ref == pos0 and not r.is_unmapped:
                if q is None: qpos = None; break
                qpos = q; break
        if qpos is None: continue
        base = seq[qpos]; bq = quals[qpos]
        readlen = len(seq)
        dist_to_end = min(qpos, readlen - 1 - qpos)
        recs.append(dict(start=r.reference_start, strand="-" if r.is_reverse else "+",
                         mapq=r.mapping_quality, base=base, bq=bq, qpos=qpos,
                         readlen=readlen, dist=dist_to_end, nm=r.get_tag("NM") if r.has_tag("NM") else None))
    lens = [x["readlen"] for x in recs]
    print("n_reads", len(recs), "readlen set", sorted(set(lens)))
    ref_reads = [x for x in recs if x["base"] == REF]
    alt_reads = [x for x in recs if x["base"] == ALT]
    other = [x for x in recs if x["base"] not in (REF, ALT)]
    print("ref", len(ref_reads), "alt", len(alt_reads), "other", len(other))
    for x in sorted(alt_reads, key=lambda z: z["dist"]):
        print("  ALT", {k: x[k] for k in ("start","strand","mapq","bq","qpos","readlen","dist","nm")})
    # end-mismatch signature among REF reads: distribution of dist-to-end
    import collections
    d = collections.Counter(x["dist"] for x in ref_reads)
    print("REF dist-to-end histogram:", dict(sorted(d.items())))
    # alt dist histogram
    d2 = collections.Counter(x["dist"] for x in alt_reads)
    print("ALT dist-to-end histogram:", dict(sorted(d2.items())))
    # overall local mismatch burden in window, all reads (non-ref bases anywhere)
    mis = collections.Counter(); tot = 0
    for r in bam.fetch(CHROM, pos0-30, pos0+30):
        if r.is_secondary or r.is_supplementary or r.is_unmapped or r.is_duplicate: continue
        aps = r.get_aligned_pairs(matches_only=True)
        tot += 1
        for q, ref in aps:
            if pos0-30 <= ref <= pos0+30:
                b = r.query_sequence[q]
                if b != "C":  # placeholder replaced below
                    pass
    # simpler: count non-ref (vs locus ref base assumption) mismatches per read in a 21bp window using first base of each read's alignment is wrong; skip
    # check base identity at locus among 'other'
    print("other bases:", collections.Counter(x["base"] for x in other))
    # fraction of alt reads in last 10 bp of read vs ref
    la = sum(1 for x in alt_reads if x["qpos"] >= x["readlen"]-10 or x["qpos"] <= 9)
    lr = sum(1 for x in ref_reads if x["qpos"] >= x["readlen"]-10 or x["qpos"] <= 9)
    print(f"frac in terminal 10bp: alt {la}/{len(alt_reads)}  ref {lr}/{len(ref_reads)}")
    # paired mate check for alt reads: proper pair etc
    return

analyze(open_tumor(), "TUMOR")
analyze(open_normal(), "NORMAL")
