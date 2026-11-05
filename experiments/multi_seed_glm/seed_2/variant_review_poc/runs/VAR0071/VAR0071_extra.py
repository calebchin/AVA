# VAR0071 extra read-level features (local copy; uses shared venv + scripts/bam_access read-only)
import sys, json, statistics
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr12", 20487032, "C", "T"
p0 = POS - 1  # 0-based

out = {}

def pileup_stats(bam, label):
    ref_nms, alt_nms, other = [], [], {}
    alt_pos_in_read, read_len = [], []
    alt_reads_detail = []
    aln = bam.fetch(CHROM, POS - 1, POS)
    for r in aln:
        if r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_unmapped:
            continue
        seq = r.query_sequence
        qual = r.query_qualities
        if r.reference_start <= p0 and r.reference_end is not None and r.reference_end > p0:
            try:
                pairs = r.get_aligned_pairs(matches_only=True)
            except Exception:
                continue
            idx = None
            for qpos, rpos in pairs:
                if rpos == p0:
                    idx = qpos
                    break
            if idx is None:
                continue
            base = seq[idx].upper()
            bq = qual[idx]
            nm = r.get_tag("NM") if r.has_tag("NM") else None
            read_len.append(r.query_length)
            # position of variant base within the read
            if base == ALT:
                alt_nms.append(nm)
                alt_pos_in_read.append(idx / r.query_length)
                alt_reads_detail.append({
                    "name": r.query_name, "strand": "-" if r.is_reverse else "+",
                    "bq": int(bq), "mapq": int(r.mapping_quality),
                    "pos_frac_in_read": round(idx / r.query_length, 3),
                    "read_len": r.query_length, "nm": nm,
                    "start": r.reference_start,
                    "mate_start": (r.next_reference_start if r.next_reference_start is not None else None),
                })
            elif base == REF:
                ref_nms.append(nm)
            else:
                other[base] = other.get(base, 0) + 1
    out[label] = {
        "ref_n_nm_median": statistics.median(ref_nms) if ref_nms else None,
        "ref_n_nm_mean": round(sum(ref_nms) / len(ref_nms), 3) if ref_nms else None,
        "ref_nm_hist": {str(k): ref_nms.count(k) for k in sorted(set(ref_nms))},
        "alt_nm_hist": {str(k): alt_nms.count(k) for k in sorted(set(alt_nms))},
        "other_bases": other,
        "alt_pos_frac_in_read": [round(x, 3) for x in alt_pos_in_read],
        "alt_reads_detail": alt_reads_detail,
    }

pileup_stats(open_tumor(), "tumor")
pileup_stats(open_normal(), "normal")

# sequence context: bases from ref-covering reads around the locus (indel/homopolymer check)
bam = open_tumor()
from collections import Counter
ctx = Counter()
for r in bam.fetch(CHROM, p0 - 3, p0 + 4):
    if r.is_duplicate or r.is_secondary or r.is_supplementary:
        continue
    seq = r.query_sequence
    try:
        pairs = dict((rpos, qpos) for qpos, rpos in r.get_aligned_pairs(matches_only=True))
    except Exception:
        continue
    window = []
    for rp in range(p0 - 3, p0 + 4):
        if rp in pairs:
            window.append(seq[pairs[rp]].upper())
        else:
            window.append("-")
    if len(window) == 7:
        ctx["".join(window)] += 1
out["context_7bp_counts_tumor"] = ctx.most_common()

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0071/evidence.json", "r") as f:
    ev = json.load(f)
ev["extra_derived_features"] = out
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0071/evidence.json", "w") as f:
    json.dump(ev, f, indent=2)
print(json.dumps(out, indent=2))