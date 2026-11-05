"""VAR0164 custom context checks (my modified copy of the shared extractor).

What I added beyond the shared extractor:
  - read-level re-derivation of the pileup with mate-overlap double-count check
    (are the ALT reads distinct fragments, or one fragment counted twice via
    overlapping mates?);
  - +/-60bp window scan: for each ALT-supporting read, the number of mismatches
    it carries at OTHER positions vs the window majority consensus, to detect a
    local misalignment cluster dragging ALT-like evidence to this locus (NM=1
    from the shared extractor already suggested cleanliness; this confirms the
    single mismatch is the variant itself and nothing else is clustered);
  - ALT-support comparison across the whole window: does any other window
    position show ALT-like support in the same reads?
Note: BAM SEQ is stored reference-forward, so read bases are NOT re-complemented.
"""
import sys, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr1", 199636528, "A", "G"
P0 = POS - 1  # 0-based
FLANK = 60

def readbases(r):
    """Return [(ref_pos, read_base_f orientation)] for matched pairs.
    BAM SEQ is stored in reference-forward orientation, so no complementing."""
    seq = r.query_sequence
    if seq is None:
        return []
    out = []
    for a in r.get_aligned_pairs(matches_only=True):
        rp, qp = a[1], a[0]
        if rp is None or qp is None or qp >= len(seq):
            continue
        out.append((rp, seq[qp].upper()))
    return out

def scan(fh, tag):
    # pass 1: reads overlapping P0, alt-support detection + fragment identity
    alt_reads = []
    n_cov = 0
    for r in fh.fetch(CHROM, P0, P0 + 1):
        if r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_unmapped:
            continue
        if not (r.reference_start <= P0 < r.reference_end):
            continue
        d = dict(readbases(r))
        b = d.get(P0)
        n_cov += 1
        if b == ALT:
            alt_reads.append({
                "name": r.query_name,
                "strand": "-" if r.is_reverse else "+",
                "ref_start_1": r.reference_start + 1,
                "ref_end_1": r.reference_end,
                "mapq": r.mapping_quality,
                "mate_start_1": r.next_reference_start + 1,
                "is_proper": r.is_proper_pair,
            })
    names = collections.Counter(x["name"] for x in alt_reads)
    # mate-overlap double-count: same name, opposite strands, overlapping spans
    mate_overlap = 0
    for i, x in enumerate(alt_reads):
        for y in alt_reads[i + 1:]:
            if x["name"] == y["name"] and x["strand"] != y["strand"] and \
               x["ref_start_1"] < y["ref_end_1"] and y["ref_start_1"] < x["ref_end_1"]:
                mate_overlap += 1
    # pass 2: window consensus + mismatch burden of ALT reads at other positions
    counts = collections.defaultdict(collections.Counter)
    for r in fh.fetch(CHROM, P0 - FLANK, P0 + FLANK + 1):
        if r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_unmapped:
            continue
        for rp, b in readbases(r):
            counts[rp][b] += 1
    cons = {rp: c.most_common(1)[0][0] for rp, c in counts.items()}
    extra_mis = collections.Counter()
    per_read = []
    altset = set(x["name"] for x in alt_reads)
    for r in fh.fetch(CHROM, P0 - FLANK, P0 + FLANK + 1):
        if r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_unmapped:
            continue
        if r.query_name not in altset:
            continue
        mm = [(rp, b, cons.get(rp)) for rp, b in readbases(r)
              if rp != P0 and b != cons.get(rp)]
        extra_mis[len(mm)] += 1
        per_read.append({"name_idx": sorted(altset).index(r.query_name),
                         "extra_mismatches": len(mm),
                         "positions": [p - P0 + POS for p, b, c in mm][:10]})
    # window: per-position count of ALT base (context: are other nearby positions
    # ALSO showing G support in the same reads?)
    win_alt = {}
    for rp, bcount in sorted(counts.items()):
        if rp == P0:
            continue
        g = bcount.get(ALT, 0)
        tot = sum(bcount.values())
        if g > 0 and g / max(tot, 1) > 0.1:
            win_alt[rp - P0 + POS] = {"alt": g, "tot": tot}
    return {
        "tag": tag,
        "reads_covering_locus": n_cov,
        "n_alt_reads": len(alt_reads),
        "alt_read_names_counted": dict(names),
        "alt_mate_overlap_pairs": mate_overlap,
        "alt_reads_by_readname_distinct": len(names),
        "alt_reads_extra_mismatch_histogram": dict(extra_mis),
        "alt_reads_extra_mismatch_per_read": per_read,
        "window_positions_with_alt_frac_gt_10pct": win_alt,
        "alt_read_table": alt_reads,
    }

res = {}
for tag, fh in (("tumor", open_tumor()), ("normal", open_normal())):
    res[tag] = scan(fh, tag)
print(json.dumps(res, indent=2))
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0164/custom_check.json", "w") as f:
    json.dump(res, f, indent=2)