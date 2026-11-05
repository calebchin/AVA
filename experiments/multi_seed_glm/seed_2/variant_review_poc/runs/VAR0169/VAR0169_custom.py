"""Custom context check for VAR0169 (chr11:42294699 A>T).

Computes, over a +-50bp window:
  - NM tag distribution of tumor reads passing through the site (ref vs alt reads)
  - per-position non-ref base counts ("noise profile") in tumor and normal,
    to see whether this locus is generally noisy (misalignment hotspot) or clean.
Uses the shared read-only bam_access helper.
"""
import sys, json, collections

SCR = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts"
sys.path.insert(0, SCR)
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr11", 42294699, "A", "T"
WIN = 50
start0 = POS - 1 - WIN          # 0-based
end0 = POS - 1 + WIN + 1        # exclusive


def noise_profile(alnfile):
    counts = collections.defaultdict(collections.Counter)
    nm_ref, nm_alt = [], []
    for p in alnfile.fetch(reference=CHROM, start=start0, end=end0):
        if p.is_unmapped or p.is_duplicate or p.is_secondary or p.is_supplementary:
            continue
        seq = p.query_sequence
        if seq is None:
            continue
        qual = p.query_qualities
        nm = p.get_tag("NM") if p.has_tag("NM") else None
        refpos = p.reference_start
        base_at_site = None
        for qpos, rpos in p.get_aligned_pairs(matches_only=True):
            if rpos is None or qpos is None:
                continue
            if rpos == POS - 1:
                base_at_site = seq[qpos]
            if start0 <= rpos < end0:
                counts[rpos][seq[qpos]] += 1
        if base_at_site is not None:
            if base_at_site == ALT:
                nm_alt.append(nm)
            else:
                nm_ref.append(nm)
    return counts, nm_ref, nm_alt


out = {"window": [start0 + 1, end0], "samples": {}}
for name, opener in (("tumor", open_tumor), ("normal", open_normal)):
    f = opener()
    counts, nm_ref, nm_alt = noise_profile(f)
    tot = {r + 1: sum(c.values()) for r, c in counts.items()}
    nonref = {r + 1: sum(n for b, n in c.items() if b != REF) for r, c in counts.items()}
    site = POS
    out["samples"][name] = {
        "nm_ref_reads": {"n": len(nm_ref), "median": sorted(nm_ref)[len(nm_ref) // 2] if nm_ref else None,
                          "mean": round(sum(nm_ref) / len(nm_ref), 3) if nm_ref else None,
                          "nm_ge3": sum(1 for n in nm_ref if n >= 3)},
        "nm_alt_reads": {"n": len(nm_alt), "values": nm_alt},
        "site_total": tot.get(site, 0),
        "site_nonref": nonref.get(site, 0),
        "window_mean_depth": round(sum(tot.values()) / max(len(tot), 1), 1),
        "positions_nonref_gt2": {str(r): n for r, n in sorted(nonref.items()) if n > 2},
    }
    f.close()

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0169/custom_context.json", "w") as fh:
    json.dump(out, fh, indent=2, default=str)
print(json.dumps(out, indent=2, default=str))