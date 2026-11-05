import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

POS0 = 150016450 - 1
CHROM = "chr7"

def show(name, bam):
    print("="*25, name)
    for r in bam.fetch(CHROM, POS0-1, POS0+2):
        if r.is_unmapped or r.is_secondary or r.is_supplementary:
            continue
        seq = r.query_sequence; qual = r.query_qualities
        if seq is None: continue
        rp = r.get_reference_positions(full_length=False)
        idx = None
        for i,p in enumerate(rp):
            if p==POS0: idx=i; break
        if idx is None: continue
        if seq[idx] != "C":   # only interested in the alt-carrying reads here
            continue
        print("ALT READ qname=%s tlen=%d strand=%s mq=%d start=%d end=%d len=%d mate_start=%s mate_strand=%s" % (
            r.query_name, r.template_length, "-" if r.is_reverse else "+", r.mapping_quality,
            r.reference_start+1, r.reference_end, len(seq), r.next_reference_start+1,
            "-" if r.mate_is_reverse else "+"))
        # now fetch the whole fragment: reads with same qname
        for rr in bam.fetch(CHROM, r.next_reference_start, r.next_reference_start+300):
            if rr.query_name == r.query_name and rr.is_reverse == r.is_reverse:
                continue  # the read itself
            if rr.query_name == r.query_name:
                rrq = rr.query_sequence; rrqual = rr.query_qualities
                rrp = rr.get_reference_positions(full_length=False)
                i2 = None
                for i,p in enumerate(rrp):
                    if p==POS0: i2=i; break
                if i2 is None:
                    print("   MATE qname=%s does NOT span the site: start=%d end=%d len=%d mq=%d seq_tail=%s" % (
                        rr.query_name, rr.reference_start+1, rr.reference_end, len(rrq), rr.mapping_quality, rrq[-12:]))
                else:
                    print("   MATE qname=%s spans site: base=%s bq=%d mq=%d strand=%s start=%d end=%d len=%d" % (
                        rr.query_name, rrq[i2], rrqual[i2], rr.mapping_quality,
                        "-" if rr.is_reverse else "+", rr.reference_start+1, rr.reference_end, len(rrq)))

show("TUMOR", bam_access.open_tumor())
show("NORMAL", bam_access.open_normal())
