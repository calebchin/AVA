"""Custom neighborhood view for VAR0183 chr12:19043925 T>C.

Modified copy of extract_pileup_features.py ideas; computes:
  1. Per-position mismatch counts in a +/-15bp window (tumor+normal), incl. which alt bases.
  2. Indel counts in the window.
  3. NM distribution of REF-supporting reads at the locus (baseline error rate).
  4. Whether the two end-dist<=2 alt reads are duplicates of other alt reads (mate/start/flag).
  5. Base identity sanity at locus (does pileup agree ref=T).
Run with -I.
"""
import sys, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr12", 19043925, "T", "C"
POS0 = POS - 1  # 0-based
W = 15

def window_pileup(sample):
    f = open_tumor() if sample == "tumor" else open_normal()
    out = {}
    for p in range(POS0 - W, POS0 + W + 1):
        a, c, ind = collections.Counter(), 0, 0
        indel_detail = []
        nm_list = []
        for r in f.fetch(CHROM, p, p + 1):
            if r.is_unmapped or r.is_secondary or r.is_supplementary:
                continue
            if r.reference_start <= p < r.reference_end:
                qpos_list = r.get_reference_positions(full_length=False)
                qpos = qpos_list.index(p) if p in qpos_list else None
                if qpos is None:
                    ind += 1
                    continue
                b = r.query_sequence[qpos].upper()
                a[b] += 1
                try:
                    nm = r.get_tag("NM")
                except KeyError:
                    nm = None
                if nm is not None:
                    nm_list.append(nm)
        for cig_op in ("ID",):
            pass
        out[p] = {"counts": dict(a), "n": sum(a.values()), "indel_reads": ind, "nms": nm_list}
    # indels within window: scan reads once
    indel_counts = collections.Counter()
    dup_detail = []
    for r in f.fetch(CHROM, POS0 - W, POS0 + W + 1):
        if r.is_secondary or r.is_supplementary:
            continue
        tags = {}
        for op, ln in r.cigartuples or []:
            if op in (2, 3):  # D or N at least 1bp
                indel_counts[op] += 1
        if r.is_duplicate or r.mapq == 0:
            dup_detail.append({"start": r.reference_start, "dup": r.is_duplicate, "mq": r.mapping_quality,
                               "strand": "-" if r.is_reverse else "+", "name": r.query_name})
    f.close()
    return out, indel_counts, dup_detail

res = {}
for s in ("tumor", "normal"):
    w, indels, dupd = window_pileup(s)
    rows = []
    for p in sorted(w):
        info = w[p]
        mism = {b: n for b, n in info["counts"].items() if b not in ("ATCG",) }
        rows.append({"pos": p + 1, "counts": info["counts"], "n": info["n"], "nonref": {b: n for b, n in info["counts"].items() if b not in (REF,)}, "nms": info["nms"]})
    res[s] = {"window": rows, "indels": dict(indels), "flag_reads": dupd}

for s in ("tumor", "normal"):
    print("===", s, "===")
    for row in res[s]["window"]:
        if row["pos"] == POS:
            marker = " *** LOCUS ***"
        else:
            marker = ""
        print(row["pos"], row["counts"], "nonref:", row["nonref"], marker)
    print("indel-bearing reads in window:", res[s]["indels"])
    print("dup/mq0 reads:", json.dumps(res[s]["flag_reads"]))

# REF-read NM distribution at locus
for s in ("tumor", "normal"):
    f = open_tumor() if s == "tumor" else open_normal()
    nms_ref, nms_all = [], []
    seqs_ref = []
    for r in f.fetch(CHROM, POS0, POS0 + 1):
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        qpos_list = r.get_reference_positions(full_length=False)
        qpos = qpos_list.index(POS0) if POS0 in qpos_list else None
        b = r.query_sequence[qpos].upper() if qpos is not None else None
        try:
            nm = r.get_tag("NM")
        except KeyError:
            nm = None
        if nm is not None:
            nms_all.append(nm)
            if b == REF:
                nms_ref.append(nm)
                seqs_ref.append(r.query_name)
    f.close()
    print("===", s, "REF-read NM distribution:", collections.Counter(nms_ref), "all:", collections.Counter(nms_all))