import sys, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

POS = 65909012
SITES = {65909012, 65909014, 65909016, 65909018, 65909019}

for name, fh in (("tumor", open_tumor()), ("normal", open_normal())):
    per_read = collections.defaultdict(list)
    for r in fh.fetch("chr5", POS - 20, POS + 20):
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        if r.query_sequence is None or r.query_qualities is None:
            continue
        for qp, rp in r.get_aligned_pairs(matches_only=True):
            if rp is None or (rp + 1) not in SITES:
                continue
            b = r.query_sequence[qp]
            if b in "ACGT":
                per_read[(name, r.query_name, "+" if not r.is_reverse else "-", r.reference_start + 1)].append((rp + 1, b, r.query_qualities[qp]))
    for k, v in sorted(per_read.items()):
        # only print reads carrying a non-consensus base at these sites
        pass
    # collapse: report reads with mismatches
    print("==", name)
    for (nm, qn, sd, st), v in sorted(per_read.items()):
        mism = [x for x in v if x[1] not in ("A", "G", "C", "T") or x[0] != x[0]]
        # consensus: 09012 A, 09014 A, 09016 A, 09018 A, 09019 T
        cons = {65909012: "A", 65909014: "A", 65909016: "A", 65909018: "A", 65909019: "T"}
        m = [(p, b, q) for (p, b, q) in v if cons.get(p) and b != cons[p]]
        if m:
            print(qn, sd, "start", st, "mismatches:", m)