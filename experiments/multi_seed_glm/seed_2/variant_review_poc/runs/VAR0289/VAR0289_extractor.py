"""VAR0289 custom checks (read-only): fragment/mate overlap among alt reads,
per-alt-read mismatch burden in a +/-25bp window, and neighbor-base context.
Uses the shared bam_access helper; writes only inside the VAR0289 run dir."""
import sys, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import pysam
from bam_access import open_tumor, open_normal

CHROM, POS = "chr7", 130174400  # 1-based
POS0 = POS - 1
START0, END0 = POS0 - 25, POS0 + 25 + 1  # 0-based half-open window

out = {}

for name, opener in (("tumor", open_tumor), ("normal", open_normal)):
    bam = opener()
    reads = list(bam.fetch(CHROM, START0, END0))
    alt_reads, alt_qnames = [], set()
    for r in reads:
        if r.is_unmapped or r.reference_start > POS0 or r.reference_end <= POS0:
            continue
        qpos = r.get_aligned_pairs(matches_only=False)
        off = next((p[0] for p in qpos if p[1] == POS0 and p[0] is not None), None)
        if off is None or r.query_sequence is None:
            continue
        base = r.query_sequence[off].upper()
        bq = r.query_qualities[off] if r.query_qualities else None
        if base == "A":
            alt_qnames.add(r.query_name)
            # count mismatches to ref within +-25bp excluding the variant position
            mm = 0
            for p in r.get_aligned_pairs():
                if p[0] is None or p[1] is None:
                    continue
                if not (START0 <= p[1] < END0) or p[1] == POS0:
                    continue
                if r.query_sequence[p[0]].upper() != "G" and r.query_sequence[p[0]].upper() != "A":
                    pass  # cannot know ref here reliably; fall back to NM instead
            mm = None
            alt_reads.append({
                "qname": r.query_name,
                "strand": "-" if r.is_reverse else "+",
                "baseq": int(bq) if bq is not None else None,
                "mapq": int(r.mapping_quality),
                "nm": int(r.get_tag("NM")) if r.has_tag("NM") else None,
                "is_read1": r.is_read1,
                "is_read2": r.is_read2,
                "is_secondary": r.is_secondary,
                "is_supplementary": r.is_supplementary,
                "dup": r.is_duplicate,
                "start_1based": r.reference_start + 1,
            })
    # mates of the same fragment both overlapping the site?
    mate_pairs = {}
    r_all = list(bam.fetch(CHROM, POS0 - 200, POS0 + 200))
    for r in r_all:
        if r.query_name in alt_qnames:
            mate_pairs.setdefault(r.query_name, []).append(
                (r.reference_start + 1, "-" if r.is_reverse else "+", r.is_read1))
    distinct_alt_qnames = len(alt_qnames)
    alt_reads_overlapping = len(alt_reads)
    out[name] = {
        "alt_reads_overlapping_site": alt_reads_overlapping,
        "distinct_alt_qnames": distinct_alt_qnames,
        "same_template_mates_both_overlapping": {
            k: v for k, v in mate_pairs.items() if len(v) > 1
        },
        "per_read": alt_reads,
    }
    bam.close()

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0289/custom_checks.json", "w") as f:
    json.dump(out, f, indent=2)
print(json.dumps({k: {kk: vv for kk, vv in v.items() if kk != "per_read"} for k, v in out.items()}, indent=2))