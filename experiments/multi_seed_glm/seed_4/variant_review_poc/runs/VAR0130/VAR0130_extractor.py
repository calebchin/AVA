import sys, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
import pysam

CHROM, POS, REF, ALT = "chr22", 33944676, "C", "A"
p0 = POS - 1

def nm(read):
    for t, v in read.tags:
        if t == "NM":
            return v
    return None

for name, bam in (("tumor", open_tumor()), ("normal", open_normal())):
    print("====", name)
    # local sequence context from reference
    try:
        seq = bam.fetch(CHROM, p0 - 10, p0 + 11).__next__  # placeholder
    except Exception:
        pass
    refseq = None
    try:
        for chunk in bam.pileup(CHROM, p0, p0 + 1):
            pass
    except Exception:
        pass
    # per-read inspection
    n_alt = n_ref = 0
    nm_counts = {}
    details = []
    for read in bam.fetch(CHROM, p0, p0 + 1):
        if read.is_secondary or read.is_supplementary or read.is_duplicate:
            continue
        if not read.is_proper_pair:
            pass
        seqs = read.query_sequence
        quals = read.query_qualities
        pos_on_read = None
        rpos = read.reference_start
        for qp, rp in read.get_aligned_pairs(matches_only=True):
            if rp == p0:
                pos_on_read = qp
                break
        if pos_on_read is None:
            continue
        base = seqs[pos_on_read]
        bq = quals[pos_on_read]
        key = base
        nmm = nm(read)
        nm_counts.setdefault(key, {}).setdefault(nmm, 0)
        nm_counts[key][nmm] += 1
        if base == ALT:
            n_alt += 1
            details.append({
                "qname": read.query_name, "strand": "-" if read.is_reverse else "+",
                "bq": bq, "mq": read.mapping_quality, "nm": nmm,
                "start": read.reference_start, "end": read.reference_end,
                "readlen": read.query_length,
                "mate_pos": (read.next_reference_start, read.is_proper_pair),
                "tlen": read.template_length,
                "bases_around": seqs[max(0, pos_on_read-5):pos_on_read+6],
            })
        elif base == REF:
            n_ref += 1
    print("ref count:", n_ref, "alt count:", n_alt)
    print("NM distribution by called base:", json.dumps(nm_counts))
    for d in details:
        print("ALT read:", json.dumps(d))