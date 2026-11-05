import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access
from itertools import groupby

ch, pos1 = "chr7", 95038129
pos0 = pos1 - 1

bt = bam_access.open_tumor()
alns = []
for col in bt.pileup(ch, pos0, pos0+1, truncate=True, stepper="nofilter",
                     max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
    if col.reference_pos != pos0:
        continue
    alns = [pr.alignment for pr in col.pileups]

def nm_win(a, win=10):
    if a.query_sequence is None or a.query_qualities is None: return None
    refseq = a.get_reference_sequence()
    mm = 0
    for qr, rr in a.get_aligned_pairs(matches_only=True):
        b = a.query_sequence[qr].upper()
        rb = refseq[rr - a.reference_start].upper() if 0 <= rr - a.reference_start < len(refseq) else None
        if rb is not None and b != rb and pos0-win <= rr <= pos0+win:
            mm += 1
    return mm

short = {"n":0, "with_mm":0, "mean_mm":[]}
long_ = {"n":0, "with_mm":0, "mean_mm":[]}
for a in alns:
    if a.is_duplicate or a.is_secondary or a.is_supplementary or a.is_qcfail: continue
    qpos = None
    for qr, rr in a.get_aligned_pairs(matches_only=True):
        if rr == pos0: qpos = qr; break
    if qpos is None: continue
    base = a.query_sequence[qpos].upper()
    if base != "T": continue
    w = nm_win(a)
    bucket = short if (a.query_length or 0) <= 63 else long_
    bucket["n"] += 1
    bucket["mean_mm"].append(w)
    if w and w > 0: bucket["with_mm"] += 1
print("short ref reads (<=63bp):", short, "mean_mm:", round(sum(short["mean_mm"])/max(1,len(short["mean_mm"])),3))
print("long ref reads (>63bp):", long_, "mean_mm:", round(sum(long_["mean_mm"])/max(1,len(long_["mean_mm"])),3))

# also: distribution of BQ at variant base among ref reads, and the exact ref seq ±6bp
bqs = [int(a.query_qualities[qpos]) for a in alns if not a.is_duplicate and not a.is_secondary and not a.is_supplementary and not a.is_qcfail for qr,rr in a.get_aligned_pairs(matches_only=True) if rr==pos0 and a.query_sequence[qr].upper()=="T"]
bqs.sort()
print("ref BQ dist: n=%d median=%s p10=%s p25=%s frac<20=%.3f frac<25=%.3f" % (len(bqs), bqs[len(bqs)//2], bqs[len(bqs)//10], bqs[len(bqs)//4], sum(1 for x in bqs if x<20)/len(bqs), sum(1 for x in bqs if x<25)/len(bqs)))

# ref sequence context +-15 from the local reads
for a in alns:
    if a.is_duplicate or a.is_secondary or a.is_supplementary: continue
    refseq = a.get_reference_sequence()
    s = max(0, pos0 - a.reference_start - 15); e = min(len(refseq), pos0 - a.reference_start + 16)
    if e > s:
        print("ref ctx:", refseq[s:e])
        break
bt.close()
