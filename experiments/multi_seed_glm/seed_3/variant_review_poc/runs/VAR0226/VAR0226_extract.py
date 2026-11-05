import sys, statistics, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

POS = 134864064  # 0-based for chr4:134864065

def pct(x, q):
    if not x: return None
    x = sorted(x); k = (len(x)-1)*q
    f = int(k); c = min(f+1, len(x)-1)
    return x[f] + (x[c]-x[f])*(k-f)

def analyze(handle, name):
    nm_ref, nm_alt, bq_ref, bq_alt, other_counts = [], [], [], [], collections.Counter()
    n_fwd_ref = n_rev_ref = n_fwd_alt = n_rev_alt = 0
    starts_alt, starts_ref = set(), set()
    for r in handle.fetch("chr4", POS-60, POS+60):
        if r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_unmapped:
            continue
        seq = r.query_sequence
        if seq is None: continue
        # find query offset at POS via pileup-free approach: use get_aligned_pairs
        pairs = dict((rp, q) for q, rp in r.get_aligned_pairs() if rp is not None and q is not None)
        q_at = pairs.get(POS)
        if q_at is None: continue
        base = seq[q_at].upper()
        bq_list = r.query_qualities
        bq = bq_list[q_at] if bq_list is not None else -1
        nm = r.get_tag("NM") if r.has_tag("NM") else None
        fwd = not r.is_reverse
        md = "ref"
        if base == "G": md = "ref"
        elif base == "C": md = "alt"
        else: other_counts[base] += 1
        if md == "ref":
            nm_ref.append(nm); bq_ref.append(bq); starts_ref.add((r.reference_start, fwd))
            if fwd: n_fwd_ref += 1
            else: n_rev_ref += 1
        else:
            nm_alt.append(nm); bq_alt.append(bq); starts_alt.add((r.reference_start, fwd))
            if fwd: n_fwd_alt += 1
            else: n_rev_alt += 1
        if r.reference_start <= POS <= r.reference_end - 1:
            # mismatch burden within read: count total mismatches = NM (no indels check)
            pass
    out = {
        "sample": name,
        "ref_reads": len(bq_ref), "alt_reads": len(bq_alt),
        "other": dict(other_counts),
        "nm_ref_med": pct(nm_ref, 0.5), "nm_ref_mean": round(sum(x for x in nm_ref if x is not None)/len(nm_ref),2) if nm_ref else None,
        "nm_alt_med": pct(nm_alt, 0.5), "nm_alt_mean": round(sum(x for x in nm_alt if x is not None)/len(nm_alt),2) if nm_alt else None,
        "nm_ref_dist": dict(collections.Counter(nm_ref)),
        "nm_alt_dist": dict(collections.Counter(nm_alt)),
        "bq_ref": collections.Counter(bq_ref).most_common(5),
        "alt_fwd/rev": (n_fwd_alt, n_rev_alt),
        "ref_fwd/rev": (n_fwd_ref, n_rev_ref),
        "ref_starts_with_strand": len(starts_ref), "alt_starts_with_strand": len(starts_alt),
    }
    return out

th = open_tumor(); nh = open_normal()
import json
res = [analyze(th, "tumor"), analyze(nh, "normal")]
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/runs/VAR0226/custom_nm_check.json", "w") as f:
    json.dump(res, f, indent=1, default=str)
print(json.dumps(res, indent=1, default=str))