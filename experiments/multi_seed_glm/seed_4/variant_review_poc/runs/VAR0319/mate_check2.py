import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

POS0 = 150016450 - 1
CHROM = "chr7"
LO, HI = POS0 - 350, POS0 + 350   # window wide enough to catch mates of short inserts

def run(name, path_open):
    bam1 = path_open()
    alts, seen = [], set()
    for r in bam1.fetch(CHROM, POS0-1, POS0+2):
        if r.is_unmapped or r.is_secondary or r.is_supplementary: continue
        seq = r.query_sequence
        if seq is None or r.query_name in seen: continue
        rp = r.get_reference_positions()
        idx = None
        for i,p in enumerate(rp):
            if p == POS0: idx = i; break
        if idx is None: continue
        seen.add(r.query_name)
        alts.append((r.query_name, r.template_length, r.is_reverse, r.mapping_quality,
                     r.reference_start, r.reference_end))
    del seen
    bam1.close()
    print("="*25, name, "distinct alt fragments:", len(alts))
    bam2 = path_open()
    for a in alts:
        qname, tlen, rev, mq, st, en = a
        print("ALT %s tlen=%d strand=%s mq=%d span=%d-%d" % (
            qname, tlen, "-" if rev else "+", mq, st+1, en))
        # scan the window for mate reads of same template (non-alt reads)
        for rr in bam2.fetch(CHROM, LO, HI):
            if rr.query_name != qname or rr.is_secondary or rr.is_supplementary:
                continue
            if rr.is_reverse == rev:
                continue
            rrq = rr.query_sequence
            rrp = rr.get_reference_positions()
            i2 = None
            for i,p in enumerate(rrp):
                if p == POS0: i2 = i; break
            if i2 is None:
                print("   MATE spans %d-%d mq=%d: does NOT cover site (distance=%s)" % (
                    rr.reference_start+1, rr.reference_end, rr.mapping_quality,
                    ("before" if rr.reference_end<=POS0 else "after")))
            else:
                print("   MATE COVERS site: base=%s bq=%s mq=%d strand=%s span=%d-%d" % (
                    rrq[i2], rr.query_qualities[i2], rr.mapping_quality,
                    "-" if rr.is_reverse else "+", rr.reference_start+1, rr.reference_end))
    bam2.close()

run("TUMOR", bam_access.open_tumor)
run("NORMAL", bam_access.open_normal)
