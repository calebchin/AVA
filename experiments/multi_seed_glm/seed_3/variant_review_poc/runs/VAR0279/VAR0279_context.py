import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
sys.path.insert(0, "/Users/calebchin/AVA".replace("AVA",""), ) if False else None
from bam_access import open_tumor, open_normal

POS = 115906968
WIN = 30

for label, opener in (("tumor", open_tumor), ("normal", open_normal)):
    counts = collections.Counter()
    indel_events = []
    for r in opener().fetch("chr12", POS-1, POS):
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        for qpos, refpos in r.get_aligned_pairs(matches_only=False):
            if refpos is None:
                continue
            if POS-1-WIN <= refpos <= POS-1+WIN:
                if r.cigartuples and any((op == 2) for op, l in r.cigartuples[:0]):  # noop
                    pass
        # simpler: scan cigar ops overlapping window
        refpos = r.reference_start
        for op, l in r.cigartuples or []:
            if op == 4:
                continue
            if op == 2:  # D
                if POS-1-WIN <= refpos <= POS-1+WIN:
                    indel_events.append(("D", refpos+1, l, r.query_name))
                refpos += l
            elif op == 1:  # I
                if POS-1-WIN <= refpos <= POS-1+WIN:
                    indel_events.append(("I", refpos+1, l, r.query_name))
            elif op == 0 or op == 7 or op == 8:
                refpos += l
            elif op == 3:
                refpos += l
        counts[refpos >= POS]  # noop
    print(label, "indel_events_window:", indel_events)

# mismatch burden of the 4 tumor alt reads across their full length already in evidence (NM 1-2)