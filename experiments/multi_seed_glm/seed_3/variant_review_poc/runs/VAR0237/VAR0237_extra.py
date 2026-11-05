import sys, statistics
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr20", 29359345, "G", "T"
POS0 = POS - 1

def summarize(handle, label):
    ref_nm, alt_nm = [], []
    ref_mq, alt_mq = [], []
    alts, refs = [], []
    for r in handle.fetch(CHROM, POS0, POS0 + 1):
        if r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_unmapped:
            continue
        if not (r.reference_start <= POS0 < r.reference_end):
            continue
        seq = r.query_sequence
        qual = r.query_qualities
        nm = r.get_tag("NM") if r.has_tag("NM") else None
        # offset in read of the position
        off = None
        rp = r.reference_start
        for qpos, rpos in r.get_aligned_pairs(matches_only=False):
            if rpos == POS0:
                off = qpos
                break
        base = seq[off] if off is not None else None
        bq = qual[off] if (off is not None and qual is not None) else None
        rec = dict(start=r.reference_start, strand="-" if r.is_reverse else "+",
                   mq=r.mapping_quality, nm=nm, base=base, bq=bq,
                   end_dist=min(off, r.query_length - off - 1) if off is not None else None,
                   read_len=r.query_length, n_cigar=sum(1 for c in r.cigartuples if c[0] in (1, 2)))
        if base == ALT:
            alts.append(rec); alt_nm.append(nm); alt_mq.append(r.mapping_quality)
        else:
            refs.append(rec); ref_nm.append(nm); ref_mq.append(r.mapping_quality)
    def ms(x):
        x = [v for v in x if v is not None]
        if not x: return None
        return (statistics.median(x), min(x), max(x), round(statistics.mean(x), 2))
    print(f"== {label} ==")
    print("ref n=%d  NM med/min/max/mean=%s  MQ med/min/max/mean=%s" % (len(refs), ms(ref_nm), ms(ref_mq)))
    print("alt n=%d  NM med/min/max/mean=%s  MQ med/min/max/mean=%s" % (len(alts), ms(alt_nm), ms(alt_mq)))
    for a in sorted(alts, key=lambda r: r["start"]):
        print("  ALT:", a)
    # ref reads with low MQ for comparison
    low = [r for r in refs if r["mq"] < 20]
    print("  ref with MQ<20: %d/%d" % (len(low), len(refs)))
    for r in sorted(low, key=lambda r: r["mq"])[:8]:
        print("   REF-lowMQ:", r["start"], r["strand"], "mq=", r["mq"], "nm=", r["nm"], "end_dist=", r["end_dist"])
    # indel burden near site on alt vs ref reads (within read)
    print("  alt cigaron indels:", [r["n_cigar"] for r in alts], " ref cigaron indels:", [r["n_cigar"] for r in refs])

for name, h in (("TUMOR", open_tumor()), ("NORMAL", open_normal())):
    summarize(h, name)
    h.close()