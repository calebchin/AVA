import sys, math
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/runs/VAR0181")
from bam_access import open_tumor, open_normal

CHROM, POS = "chr13", 45114780  # 1-based
IDX = POS - 1

def pileup(f, label):
    print("=== ", label)
    start = IDX - 60
    end = IDX + 60
    # base context around position from ref-aligned reads
    from collections import Counter, defaultdict
    perpos = defaultdict(Counter)
    for p in f.pileup(CHROM, start, end, truncate=False, stepper="nofilter", max_depth=200):
        rp = p.reference_pos
        if rp < start or rp > end:
            continue
        indels_here = 0
        for r in p.pileups:
            if not r.is_del and not r.is_refskip:
                q = r.alignment.query_sequence[r.query_position] if r.query_position is not None else "N"
                qual = r.alignment.query_qualities[r.query_position] if r.query_position is not None else 0
                perpos[rp][q] += 1
                if qual < 25:
                    perpos[rp]["lowQ"] += 1
            elif r.is_del:
                perpos[rp]["del"] += 1
    # reference of the region: use a read spanning
    refseq = None
    for r in f.fetch(CHROM, start, end):
        if r.reference_start <= start and r.reference_end and r.reference_end >= end:
            pos0 = start - r.reference_start
            refseq = r.query_sequence[pos0:pos0 + (end - start + 1)]
            break
    if refseq:
        print("context[-60..+60] ref:", refseq)
        print("marker ^ at variant pos idx 60")
    else:
        print("no single read spans full window")
    for rp in range(start, end + 1):
        c = perpos.get(rp)
        if not c:
            continue
        tot = sum(v for k, v in c.items() if k != "lowQ")
        if tot == 0:
            continue
        s = "".join(f"{k}:{v}" for k, v in c.most_common() if k != "lowQ")
        lowq = c.get("lowQ", 0)
        flag = " <== VARIANT POS" if rp == IDX else ""
        marker = " *" if (c.get("C", 0) > 0 and rp != IDX) else ""
        lowqnote = f" lowQ={lowq}" if lowq else ""
        if rp == IDX or marker or lowq > 4:
            print(f"{CHROM}:{rp+1} tot={tot} {s}{lowqnote}{flag}{marker}")

for name, opener in (("TUMOR", open_tumor), ("NORMAL", open_normal)):
    f = opener()
    pileup(f, name)
    f.close()