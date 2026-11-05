import sys, os, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

CHROM, POS = "chr7", 150016450
POS0 = POS - 1

def survey(bam, name):
    rows = []
    for r in bam.fetch(CHROM, POS0-1, POS0+2):
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        if not r.reference_start or r.mapping_quality == 0:
            pass
        seq = r.query_sequence
        qual = r.query_qualities
        if seq is None:
            continue
        # find position in read corresponding to POS0
        rp = r.get_reference_positions()
        idx = None
        for i, p in enumerate(rp):
            if p == POS0:
                idx = i
                break
        end_dist = None
        base = bq = None
        if idx is not None:
            base = seq[idx]
            bq = qual[idx]
            end_dist = min(idx, len(seq) - 1 - idx)
        # distance from read center: end_dist already covers both ends
        nm = r.get_tag("NM") if r.has_tag("NM") else None
        rows.append(dict(strand="-" if r.is_reverse else "+", mq=r.mapping_quality,
                         base=base, bq=bq, end_dist=end_dist, nm=nm,
                         start=r.reference_start, qlen=len(seq), nm_ok=nm))
    return rows

bt = bam_access.open_tumor()
bn = bam_access.open_normal()

for name, bam in (("TUMOR", bt), ("NORMAL", bn)):
    rows = survey(bam, name)
    with_base = [x for x in rows if x["base"] is not None]
    print("="*20, name, "spanning reads:", len(with_base), "/", len(rows))
    # base counts
    cnt = collections.Counter(x["base"] for x in with_base)
    print("bases:", dict(cnt))
    # end_dist distribution overall
    ed = [x["end_dist"] for x in with_base if x["end_dist"] is not None]
    ed_sorted = sorted(ed)
    print("end_dist: n=%d min=%d p25=%s med=%s p75=%s max=%d frac<=30=%s frac<=10=%s" % (
        len(ed_sorted), ed_sorted[0], ed_sorted[len(ed)//4], ed_sorted[len(ed)//2],
        ed_sorted[3*len(ed)//4], ed_sorted[-1],
        round(sum(1 for e in ed if e<=30)/len(ed),3), round(sum(1 for e in ed if e<=10)/len(ed),3)))
    # strand balance
    sb = collections.Counter(x["strand"] for x in with_base)
    print("strand:", dict(sb))
    # For alt (C) reads vs ref reads, print full rows
    alt = [x for x in with_base if x["base"] == "C"]
    ref = [x for x in with_base if x["base"] == "A"]
    for lbl, grp in (("ALT(C)", alt), ("REF(A) sample", ref)):
        edl = [x["end_dist"] for x in grp]
        mql = sorted(x["mq"] for x in grp)
        nml = [x["nm"] for x in grp if x["nm"] is not None]
        print("%s n=%d enddist=%s mq_med=%s mq=%s nm_med=%s nm=%s frac_ed<=30=%s" % (
            lbl, len(grp), sorted(edl), mql[len(mql)//2], mql,
            sorted(nml)[len(nml)//2] if nml else None, sorted(nml) if nml else None,
            round(sum(1 for e in edl if e<=30)/len(edl),3) if edl else None))
    # NM distribution of ref reads (background)
    nmr = [x["nm"] for x in ref if x["nm"] is not None]
    if nmr:
        c = collections.Counter(nmr)
        print("REF NM dist:", dict(sorted(c.items())))
        print("REF nm>=2 frac:", round(sum(1 for n in nmr if n>=2)/len(nmr),3))
    # starts of alt reads and overlaps among ref reads spanning — fragment-level
    alts = sorted(set(x["start"] for x in alt))
    print("ALT distinct starts:", alts, "qlens:", [x["qlen"] for x in alt])
    # positions read ends: compute the "other end" positions of alt reads
    for x in alt:
        print("  ALT read: start=%d end=%d len=%d mq=%d bq=%s nm=%s strand=%s end_dist=%d" % (
            x["start"]+1, x["start"]+x["qlen"], x["qlen"], x["mq"], x["bq"], x["nm"], x["strand"], x["end_dist"]))
    # do ref reads with same start exist? check read-pair mate overlap later
    sts = collections.Counter(x["start"] for x in with_base)
    print("ref starts colliding with alt starts:", {s:c for s,c in sts.items() if s in alts and x for x in [ref] } if False else "n/a")
