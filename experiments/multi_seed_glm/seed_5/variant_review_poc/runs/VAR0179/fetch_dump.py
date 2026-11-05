import sys, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
CHROM, POS = "chr8", 2919712
p0 = POS-1
for name, h in [("tumor", open_tumor()), ("normal", open_normal())]:
    print("==", name)
    for a in h.fetch(CHROM, POS-1, POS):
        if a.is_secondary or a.is_supplementary or a.is_unmapped: continue
        seq, qual = a.query_sequence, a.query_qualities
        # walk cigar to find base at p0
        rp = int(a.reference_start); qp = 0; b=bq=None
        for op, ln in (a.cigartuples or []):
            if op==0 or op==7 or op==8:
                if rp <= p0 < rp+ln:
                    b=seq[qp+p0-rp]; bq=qual[qp+p0-rp]
                rp+=ln; qp+=ln
            elif op==1: qp+=ln
            elif op==2: rp+=ln
            else:
                if op==2: pass
        if b is None and rp==p0: b="<del>"
        nm = a.get_tag("NM") if a.has_tag("NM") else "?"
        ct = a.cigartuples or []
        scl = (ct[0][1] if ct and ct[0][0]==4 else 0) + (ct[-1][1] if ct and ct[-1][0]==4 else 0)
        d_left = None; d_right=None
        if b not in (None,"<del>"):
            # read start/end ref coords
            d_left = p0 - int(a.reference_start) + 1
            ct2 = a.cigartuples
            rr = int(a.reference_start)
            qtot=0; rend_ref=None
            for op,ln in ct2:
                if op in (0,2,7,8): rr+=ln
                rr if False else None
            d_right = rr - p0  # ref distance to read's 3' aligned end
        print(a.query_name, a.is_reverse and "-" or "+", "base=%s bq=%s" % (b,bq),
              "mq=", a.mapping_quality, "flag=", a.flag, "start_ref=", int(a.reference_start)+1,
              "refspan_to_align_end=", (rr-p0) if b not in (None,"<del>") else None,
              "nm=", nm, "sc=", scl, "mate=", int(a.next_reference_start)+1 if a.next_reference_start>0 else None,
              "dup=", a.is_duplicate)
