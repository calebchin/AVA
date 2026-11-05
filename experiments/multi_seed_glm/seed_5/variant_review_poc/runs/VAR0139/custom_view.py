"""VAR0139 custom view (my own working copy; the shared extractor stays untouched).

Question this answers, without any reference FASTA:
  * Build a small multi-column pileup (site +/-10bp) for tumor and normal.
  * For every read covering the site, take the MAJORITY base at each column as the
    implied reference and count within-window disagreements ("local_mm").
  * Report NM distribution of site-covering reads split by base (ref-reads vs alt-reads)
    so we can judge whether the single alt read's NM=7 / end_dist=4 looks like
    end damage / misalignment out of family with the ref reads.
"""
import sys, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr1", 151033065, "T", "C"
POS0 = POS1 - 1
FLANK = 10
OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0139/custom_view.json"

def collect(name, bam):
    # pass 1: majority base per column
    cols = [collections.Counter() for _ in range(2 * FLANK + 1)]
    reads = {}
    for col in bam.pileup(CHROM, POS0 - FLANK, POS0 + FLANK + 1, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        rp = col.reference_pos
        if not (POS0 - FLANK <= rp <= POS0 + FLANK):
            continue
        ci = rp - (POS0 - FLANK)
        for pr in col.pileups:
            aln, qpos = pr.alignment, pr.query_position
            if qpos is None or aln.query_sequence is None or aln.is_secondary or aln.is_supplementary:
                continue
            b = aln.query_sequence[qpos].upper()
            bq = int(aln.query_qualities[qpos]) if aln.query_qualities is not None else 0
            cols[ci][b] += 1                      # count all, HQ-weighted below
            if bq >= 30:
                cols[ci][b] += 1                  # HQ bases count double
        aln_key = id(aln)
    majority = {i: (c.most_common(1)[0][0] if c else None) for i, c in enumerate(cols)}
    # pass 2: per-read local mismatch vs majority
    rows = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln, qpos = pr.alignment, pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            seq = aln.query_sequence
            local_mm = 0
            for dp in range(-FLANK, FLANK + 1):
                rp = POS0 + dp
                if not (aln.reference_start <= rp < aln.reference_end or 0 <= 0):
                    pass
            # redo properly: map each reference position in window through get_aligned_pairs
            pairs = {rp: qp for qp, rp in aln.get_aligned_pairs(matches_only=True) if rp is not None}
            for dp in range(-FLANK, FLANK + 1):
                rp = POS0 + dp
                qp = pairs.get(rp)
                if qp is None:
                    continue
                ci = dp + FLANK
                if majority[ci] is None:
                    continue
                if seq[qp].upper() != majority[ci] and (aln.query_qualities is None or aln.query_qualities[qp] >= 20):
                    local_mm += 1
            try:
                nm = int(aln.get_tag("NM"))
            except KeyError:
                nm = None
            bq = int(aln.query_qualities[qpos]) if aln.query_qualities is not None else None
            rows.append(dict(base=seq[qpos].upper(), bq=bq, mapq=int(aln.mapping_quality),
                             nm=nm, local_mm=local_mm, end_dist=min(qpos, len(seq) - 1 - qpos),
                             is_rev=aln.is_reverse,
                             ref_start=int(aln.reference_start)))
    return majority, rows

res = {}
for name, bam in (("tumor", bam_access.open_tumor()), ("normal", bam_access.open_normal())):
    majority, rows = collect(name, bam)
    ref_rows = [r for r in rows if r["base"] == REF]
    alt_rows = [r for r in rows if r["base"] == ALT]
    other = [r for r in rows if r["base"] not in (REF, ALT)]
    def dist(vals):
        return collections.Counter(vals)
    res[name] = dict(
        context_majority="".join(majority[i] or "?" for i in range(2 * FLANK + 1)),
        n_reads=len(rows),
        ref_reads=[r for r in ref_rows],
        alt_reads=[r for r in alt_rows],
        other_reads=other,
        nm_by_group={
            "ref": dict(collections.Counter(r["nm"] for r in ref_rows)),
            "alt": dict(collections.Counter(r["nm"] for r in alt_rows)),
        },
        local_mm_by_group={
            "ref": dict(collections.Counter(r["local_mm"] for r in ref_rows)),
            "alt": dict(collections.Counter(r["local_mm"] for r in alt_rows)),
        },
        end_dist_by_group={
            "ref": dict(collections.Counter(r["end_dist"] for r in ref_rows)),
            "alt": dict(collections.Counter(r["end_dist"] for r in alt_rows)),
        },
    )

with open(OUT, "w") as f:
    json.dump(res, f, indent=1)
for name, d in res.items():
    print(f"== {name} ==")
    print("context +/-10bp majority:", d["context_majority"], "(site at index", FLANK, ")")
    print(" ref-read NM dist:", d["nm_by_group"]["ref"])
    print(" alt-read NM dist:", d["nm_by_group"]["alt"])
    print(" ref-read local_mm dist:", d["local_mm_by_group"]["ref"])
    print(" alt-read local_mm dist:", d["local_mm_by_group"]["alt"])
    print(" ref-read end_dist dist:", sorted(d["end_dist_by_group"]["ref"].items()))
    print(" alt-read end_dist dist:", sorted(d["end_dist_by_group"]["alt"].items()))
    print(" alt reads detail:", d["alt_reads"])
    print(" other-base reads:", d["other_reads"])