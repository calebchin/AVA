import sys, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr10", 130438461, "A", "G"
pos0 = POS - 1
win = 30

def survey(handle, label):
    mismatch_by_pos = collections.Counter()
    depth_by_pos = collections.Counter()
    alt_reads = []
    for read in handle.fetch(CHROM, pos0 - win, pos0 + win + 1):
        if read.is_unmapped or read.is_secondary or read.is_supplementary or read.is_duplicate:
            continue
        if read.mapping_quality < 20:
            continue
        seq = read.query_sequence
        qual = read.query_qualities
        for qp, rp in read.get_aligned_pairs(matches_only=True, with_seq=False):
            if rp is None or qp is None: continue
            if pos0 - win <= rp <= pos0 + win:
                depth_by_pos[rp] += 1
                if seq[qp] != "A":  # ref base at target is A; here we count any non-ref base in window
                    # count non-ref-context: only count at rp==pos0 as specific
                    mismatch_by_pos[rp] += 1
        if read.reference_start <= pos0 < read.reference_end:
            idx = pos0 - read.reference_start
            try:
                b, q = seq[idx], qual[idx]
            except Exception:
                continue
            if b == ALT:
                alt_reads.append({"bq": q, "strand": "+" if not read.is_reverse else "-",
                                  "start": read.reference_start, "nm": read.get_tag("NM") if read.has_tag("NM") else None})
    out = {"label": label, "alt_reads_in_window": alt_reads}
    # mismatch density excluding target
    err = sum(v for k, v in mismatch_by_pos.items() if k != pos0)
    dep = sum(v for k, v in depth_by_pos.items() if k != pos0)
    out["window_err_rate_excl_target"] = err / dep if dep else None
    out["target_mismatches"] = mismatch_by_pos.get(pos0, 0)
    out["target_depth"] = depth_by_pos.get(pos0, 0)
    # count mismatches per base type at target
    return out

res = {}
with open_tumor() as t:
    res["tumor"] = survey(t, "tumor")
with open_normal() as n:
    res["normal"] = survey(n, "normal")
print(json.dumps(res, indent=1))
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0240/evidence_custom.json", "w") as f:
    json.dump(res, f, indent=1)
