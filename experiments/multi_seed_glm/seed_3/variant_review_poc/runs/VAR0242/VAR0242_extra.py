import sys, statistics, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
import pysam
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr7", 104907465, "G", "A"
# 0-based positions
p0 = POS - 1

def collect(fmt):
    nm_ref, nm_other = [], []
    alt_reads, ref_reads = [], []
    for r in fmt.fetch(CHROM, p0, p0 + 1):
        if r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_unmapped:
            continue
        if r.mapping_quality < 20:
            continue
        seq = r.query_sequence
        qual = r.query_qualities
        # find offset of the position in the read
        off = r.get_reference_positions().index(p0) if p0 in r.get_reference_positions() else None
        if off is None:
            continue
        base = seq[off]
        bq = int(qual[off]) if qual is not None else -1
        tags = dict(r.get_tags())
        nm = tags.get("NM")
        rec = {"strand": "-" if r.is_reverse else "+", "bq": bq, "pos_in_read": off,
               "readlen": r.query_length, "nm": nm, "start": r.reference_start,
               "mapq": r.mapping_quality}
        if base == ALT:
            alt_reads.append(rec)
        else:
            ref_reads.append(rec)
            if nm is not None:
                nm_ref.append(nm)
    return alt_reads, ref_reads, nm_ref

for name, opener in (("TUMOR", open_tumor), ("NORMAL", open_normal)):
    f = opener()
    alt_reads, ref_reads, nm_ref = collect(f)
    print(f"== {name} ==")
    print("alt_n=%d ref_n=%d" % (len(alt_reads), len(ref_reads)))
    if ref_reads:
        print("ref NM dist:", collections.Counter(nm_ref))
        ref_mq = [r["mapq"] for r in ref_reads]
        print("ref MQ: med=%.0f min=%d" % (statistics.median(ref_mq), min(ref_mq)))
        # mismatch context: do ref reads also carry ~1 NM (i.e., a nearby common mismatch)?
        nm_alt = [r["nm"] for r in alt_reads]
        print("alt NM dist:", collections.Counter(nm_alt))
    if alt_reads:
        pos_in = [r["pos_in_read"] for r in alt_reads]
        rl = [r["readlen"] for r in alt_reads]
        print("alt pos_in_read:", sorted(pos_in))
        print("alt readlen:", collections.Counter(rl))
        print("alt starts:", sorted(set(r["start"] for r in alt_reads)))
        # alt reads: how many distinct mate positions / fragments — approximate by start set
        fwd = sum(1 for r in alt_reads if r["strand"] == "+")
        print("alt fwd/rev: %d/%d" % (fwd, len(alt_reads) - fwd))
        for r in alt_reads:
            print("  alt", r["strand"], "bq", r["bq"], "pos_in_read", r["pos_in_read"],
                  "readlen", r["readlen"], "nm", r["nm"], "start", r["start"])
    # local sequence context +/- 5bp
    for pi in f.pileup(CHROM, p0 - 5, p0 + 6, truncate=True, stepper="nofilter"):
        refpos = pi.reference_pos + 1
        counts = collections.Counter()
        for pr in pi.pileups:
            if pr.is_del or pr.is_refskip:
                counts["del/skip"] += 1
            else:
                counts[pr.alignment.query_sequence[pr.query_position]] += 1
        marker = " <== VARIANT" if refpos == POS else ""
        print("pos %d depth %d %s%s" % (refpos, pi.nsegments, dict(counts), marker))
    f.close()