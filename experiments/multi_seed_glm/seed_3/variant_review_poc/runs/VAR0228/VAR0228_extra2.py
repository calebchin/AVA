import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
import bam_access
POS = 17037973
for label, bam, qnames in [("tumor", bam_access.open_tumor(),
    ['K00139:315:HKKFGBBXX:3:1128:8785:15662', 'K00139:315:HKKFGBBXX:3:2120:12053:3180']),
    ("normal", bam_access.open_normal(), ['K00139:316:HKKGKBBXX:3:1205:24497:8102'])]:
    seen = set()
    for r in bam.fetch("chr22", POS-1, POS):
        if r.query_name not in qnames or r.query_name in seen:
            continue
        seen.add(r.query_name)
        md = r.get_tag("MD")
        # walk MD to list substitutions at reference positions
        import re
        pos = r.reference_start + 1
        subs = []
        i = 0
        while i < len(md):
            if md[i].isdigit():
                n = 0
                while i < len(md) and md[i].isdigit():
                    n = n*10 + int(md[i]); i += 1
                pos += n
            else:
                # a stretch of substitutions
                letters = []
                while i < len(md) and md[i].isalpha() and md[i] != '^':
                    letters.append(md[i]); i += 1
                for j, L in enumerate(letters):
                    subs.append((pos + j, L))
        # convert ref positions into 0-based pairs to check seq base
        qmap = {}
        for rp, qp in r.get_aligned_pairs(matches_only=True):
            qmap[rp] = qp
        detail = []
        for rp, L in subs:
            qp = qmap.get(rp - 1)
            if qp is not None and qp < len(r.query_sequence):
                detail.append((rp, L, r.query_sequence[qp], int(r.query_qualities[qp])))
            else:
                detail.append((rp, L, "?", None))
        at_site = any(rp == POS for rp, *_ in subs)
        print(label, r.query_name, "MD=", md, "at_site=", at_site, "subs=", detail)
