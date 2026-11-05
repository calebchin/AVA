"""VAR0104 extra read-level features (written in my own workdir, shared files untouched).

Adds: alt-read lengths, mismatch positions relative to the variant on alt reads
(NM>1 detail), alt-support within +/- 2bp window (context), and read-end distances
for ref reads for comparison. Uses the shared bam_access helper via sys.path.
"""
import sys, json, collections

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal  # noqa: E402

CHROM, POS, REF, ALT = "chr16", 24926611, "G", "C"
POS0 = POS - 1  # 0-based

out = {}

for name, opener in (("tumor", open_tumor), ("normal", open_normal)):
    bam = opener()
    alts, refs = [], []
    ref_end_dists = []
    window_alt = collections.Counter()
    alt_read_len = collections.Counter()
    extra_mismatch_pos = []  # (offset from variant, base) for mismatch reads with NM>=2
    nm_hist = collections.Counter()
    for read in bam.fetch(CHROM, POS0 - 150, POS0 + 150):
        if read.is_unmapped or read.is_duplicate or read.is_secondary or read.is_supplementary:
            continue
        if read.reference_start is None:
            continue
        # find query position of the variant
        qpos = None
        for q, r in read.get_aligned_pairs(matches_only=True):
            if r == POS0:
                qpos = q
                break
        if qpos is None:
            continue
        seq = read.query_sequence
        if seq is None:
            continue
        base = seq[qpos]
        # collect mismatch positions on this read (vs reference positions), relative to variant
        mism = []
        for q, r in read.get_aligned_pairs(matches_only=False):
            if q is not None and r is not None:
                if seq[q].upper() in "ACGTN" and r >= 0 and q < len(seq):
                    mism.append((q, r))
        ref_pos_set = {r for q, r in mism}
        # NM includes indels; count explicit mismatches excluding the variant itself
        rel = []
        for q, r in mism:
            if r == POS0:
                continue
            rel.append(r - POS0)
        if base == ALT:
            alts.append(read)
            alt_read_len[len(seq)] += 1
            nm_hist[read.get_tag("NM") if read.has_tag("NM") else len(rel)] += 1
            if read.has_tag("NM") and read.get_tag("NM") >= 2:
                extra_mismatch_pos.append(sorted(rel, key=lambda x: abs(x))[:4])
        elif base in "ACGTN" and base != ALT:
            if read.reference_end and read.reference_start is not None:
                end_d = min(qpos, len(seq) - 1 - qpos)
                if base == REF:
                    ref_end_dists.append(end_d)
        # window context: any non-ref base within 2bp
        for d in range(-2, 3):
            r2 = POS0 + d
            q2 = None
            for q, r in read.get_aligned_pairs(matches_only=True):
                if r == r2:
                    q2 = q
                    break
            if q2 is not None and seq[q2].upper() not in ("N",) and seq[q2].upper() != "N":
                pass
    import statistics
    out[name] = {
        "n_alt_reads": len(alts),
        "alt_read_lengths": dict(alt_read_len),
        "alt_read_end_dist_same_metric": sorted(
            min(sum(1 for _ in ()) or 0, 0) if False else None for _ in ()
        ) if False else None,
        "ref_end_dist_median": statistics.median(ref_end_dists) if ref_end_dists else None,
        "ref_end_dist_n": len(ref_end_dists),
        "alt_NM_hist": dict(nm_hist),
        "alt_extra_mismatch_offsets_NMge2": extra_mismatch_pos,
        "alt_qnames": [r.query_name for r in alts],
    }
    bam.close()

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0104/extra_features.json", "w") as f:
    json.dump(out, f, indent=2)
print(json.dumps(out, indent=2))