import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
import collections, json

pos = 70857554
chrom = "chr2"

def scan(handle):
    out = {}
    for off in range(-15, 16):
        p = pos + off
        cnt = collections.Counter()
        for read in handle.fetch(chrom, p-1, p):
            if read.is_duplicate or read.is_secondary or read.is_supplementary:
                continue
            seq = read.query_sequence
            for qp, rp in read.get_aligned_pairs(matches_only=True):
                if qp is None or rp is None:
                    continue
                if rp + 1 == p:
                    cnt[seq[qp].upper()] += 1
        out[p] = dict(cnt)
    return out

def indels_near(handle):
    res = collections.Counter()
    for read in handle.fetch(chrom, pos-20, pos+20):
        if read.is_duplicate or read.is_secondary or read.is_supplementary:
            continue
        rpos = read.reference_start
        for op, ln in read.cigartuples or []:
            if op in (0, 7, 8):
                rpos += ln
            elif op == 1:
                if pos-15 <= rpos <= pos+15:
                    res[f"ins@{rpos+1}_len{ln}"] += 1
            elif op == 2:
                if pos-15 <= rpos <= pos+15:
                    res[f"del@{rpos+1}_len{ln}"] += 1
                rpos += ln
    return dict(res)

t = open_tumor(); n = open_normal()
res = {"tumor_pileup": scan(t), "normal_pileup": scan(n),
       "indels_tumor": indels_near(t), "indels_normal": indels_near(n)}
print(json.dumps(res))
