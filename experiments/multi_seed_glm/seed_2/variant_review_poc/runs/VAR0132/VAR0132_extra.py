import sys, json, statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr15", 57397684, "C", "T"
P0 = POS1 - 1

bt = bam_access.open_tumor()
bn = bam_access.open_normal()

def ref_context(bam, w=10):
    src = bam.filename
    try:
        seq = bam.fetch(CHROM, P0 - w, P0 + w + 1).reference_sequence if False else None
    except Exception:
        seq = None
    # use header length only; pull context from reads' reference sequence handled below
    return None

# Gather reference sequence context from any read spanning the locus
def context_from_reads(bam, w=15):
    best = None
    for r in bam.fetch(CHROM, P0, P0 + 1):
        if r.reference_start <= P0 and r.reference_end and r.reference_end > P0:
            try:
                seq = r.get_reference_sequence()
            except Exception:
                # reconstruct from get_forward_sequence + cigar mapping
                seq = None
            if not seq:
                # manual reconstruction from aligned pairs
                base = r.query_alignment_sequence
                # fall back: use aligned_pairs
                s = ""
                for qp, rp in r.get_aligned_pairs(matches_only=True):
                    if rp is not None and r.reference_start <= rp:
                        pass
                s = None
            if not seq:
                continue
            off = P0 - r.reference_start
            lo = max(0, off - w)
            hi = min(len(seq), off + w + 1)
            rel = P0 - r.reference_start
            ctx = seq[lo:hi]
            # center marker
            best = {"context_w15": ctx, "center_base": seq[rel] if 0 <= rel < len(seq) else None}
            break
    return best

# Detailed alt/ref read profile with positions along the read and neighbor misincorporations
def profile(bam):
    alts, refs = [], []
    for r in bam.fetch(CHROM, P0, P0 + 1):
        if (r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_unmapped):
            continue
        qp = r.query_alignment_start + (P0 - r.reference_start) if r.reference_start <= P0 < (r.reference_end or 0) else None
        if qp is None:
            continue
        q = r.query_sequence
        qual = r.query_qualities
        pos0 = qp  # 0-based in query
        if pos0 >= len(q):
            continue
        base = q[pos0].upper()
        rec = {
            "base": base,
            "bq": round(qual[pos0], 1),
            "mq": r.mapping_quality,
            "read_len": r.query_alignment_end - r.query_alignment_start,
            "pos_in_read_1based": pos0 + 1,
            "frac_along_read": round(pos0 / max(1, (r.query_alignment_end - r.query_alignment_start - 1)), 3),
            "strand": "-" if r.is_reverse else "+",
            "nm": r.get_tag("NM") if r.has_tag("NM") else None,
            "start": r.reference_start,
            # neighbor base agrees with reference elsewhere? count non-ref mismatches in alignment (excluding our variant) using MD-like via aligned pairs needs reference; use mismatch count minus 1 for alts
            "insert_size": r.template_length,
        }
        (alts if base == ALT else refs).append(rec)
    return alts, refs

t_alts, t_refs = profile(bt)
n_alts, n_refs = profile(bn)

out = {
    "tumor_alt_extra": t_alts,
    "tumor_alt_count": len(t_alts),
    "tumor_refs_count": len(t_refs),
    "tumor_alt_positions_along_read": sorted(x["pos_in_read_1based"] for x in t_alts),
    "tumor_alt_frac_along": sorted(x["frac_along_read"] for x in t_alts),
    "tumor_normal_alt_count": len(n_alts),
    "tumor_alt_insert_sizes_tsize": sorted(x["insert_size"] for x in t_alts),
}
# reference context from a single long-cigar read, using query_alignment_sequence mapped to reference coordinates:
for r in bt.fetch(CHROM, P0 - 20, P0 + 20):
    rs, re_ = r.reference_start, r.reference_end
    if r.is_secondary or r.is_supplementary or r.is_unmapped or r.is_duplicate:
        continue
    if rs is None or re_ is None or not (rs <= P0 - 15 and re_ >= P0 + 16):
        continue
    # build a ref-position -> base map from aligned pairs
    pairs = [(rp, r.query_sequence[qp].upper()) for qp, rp in r.get_aligned_pairs(matches_only=True)]
    d = dict(pairs)
    lo, hi = P0 - 15, P0 + 15
    ctx = "".join(d.get(p, "-") for p in range(lo, hi + 1))
    out["ref_context_pm15"] = ctx
    out["center_is"] = ctx[15]
    out["context_from_read_start"] = rs
    break

json.dump(out, open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0132/extra_features.json", "w"), indent=1)
print(json.dumps({k: v for k, v in out.items() if k != "tumor_alt_extra"}, indent=1))
