import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor
h = open_tumor()
for a in h.fetch("chr8", 2919706, 2919713):
    nm = a.get_tag("NM") if a.has_tag("NM") else "?"
    print(a.query_name, a.is_reverse,"cigar",a.cigarstring,"flag",a.flag,"mq",a.mapping_quality,
          "start",a.reference_start+1,"nm",nm,"bq_at_pos via walk:")
    rp=int(a.reference_start); qp=0
    for op,ln in a.cigartuples:
        if op in (0,7,8):
            if rp<=2919711<rp+ln:
                i=qp+2919711-rp; print("   base",a.query_sequence[i],"bq",a.query_qualities[i],"idx",i,"readlen",a.query_length)
            rp+=ln; qp+=ln
        elif op==1: qp+=ln
        elif op==2: rp+=ln
        elif op==3: qp+=ln; rp+=ln
        elif op==6: qp+=ln; rp+=ln
    print("   seq-around:", a.query_sequence[qp if False else max(0,0)][:0])
