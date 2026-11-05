"""VAR0179 custom per-read view: mismatch patterns of alt reads, local base
composition at the locus, and wider-window alt/noise context. Uses bam_access."""
import sys
import os
from collections import Counter

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal  # noqa: E402

CHROM, POS, REF, ALT = "chr8", 2919711, "C", "T"  # 0-based POS
WINDOW = 30


def read_mismatch_positions(read, ref_seq_win, win_start):
    """Positions of mismatches in the read's aligned block within the window."""
    mism = []
    qpos = read.query_alignment_start
    for refpos, base, q in read.get_aligned_pairs(matches_only=True, with_seq=True):
        if refpos is None or q is None:
            continue
        if refpos is not None:
            pass
    return mism


def detail(alnfile, name):
    out = {"sample": name, "reads": []}
    base_counts = Counter()
    for read in alnfile.fetch(CHROM, POS - WINDOW, POS + WINDOW):
        if read.is_unmapped or read.is_secondary or read.is_supplementary:
            continue
        seq = read.query_sequence
        qual = read.query_qualities
        # base at locus
        pairs = dict()
        for p in read.get_aligned_pairs(matches_only=True):
            if p[1] == POS:
                pairs["locus_base"] = p[0]
        lb = pairs.get("locus_base")
        base_at = None if lb is None else (seq[lb], int(qual[lb]))
        if base_at:
            base_counts[base_at[0]] += 1
        # per-read mismatch profile across aligned block (NM-style vs MD-like from get_aligned_pairs with_seq)
        mism_offsets = []
        for refpos_, base_r, q in (read.get_aligned_pairs(matches_only=True, with_seq=True) or []):
            try:
                qp = read.get_reference_positions().index(refpos_)
            except Exception:
                continue
            if seq[qp].upper() != base_r.upper():
                rel = refpos_ - POS
                mism_offsets.append((rel, seq[qp], base_r))
        entry = {
            "start": read.reference_start + 1,
            "mapq": read.mapping_quality,
            "strand": "+" if not read.is_reverse else "-",
            "locus_base": base_at[0] if base_at else None,
            "locus_bq": base_at[1] if base_at else None,
            "nm": read.get_tag("NM") if read.has_tag("NM") else None,
            "mism_rel_pos": [
                (r, a, b) for (r, a, b) in mism_offsets
            ][:10],
            "softclip_query": read.query_alignment_start,
            "indels_near": [
                (r - POS, l) for r, l in read.get_aligned_pairs(with_seq=False) if False
            ],
        }
        out["reads"].append(entry)
    out["base_counts_locus"] = dict(base_counts)
    return out


t = detail(open_tumor(), "tumor")
n = detail(open_normal(), "normal")
import json
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0179/custom_context.json", "w") as f:
    json.dump({"tumor": t, "normal": n}, f, indent=1)

for s in (t, n):
    print("==", s["sample"], "locus base counts:", s["base_counts_locus"])
    for r in s["reads"]:
        if r["locus_base"] == ALT or s["sample"] == "tumor":
            print({k: r[k] for k in ("start", "strand", "mapq", "locus_base", "locus_bq", "nm", "mism_rel_pos")}, "softclip", r["softclip_query"])