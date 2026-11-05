"""Custom scratch extractor for VAR0287 (chr4:46701463 C>T).

Extends the shared extractor with:
  * per-read cigar walk (M ops only) to map query base -> reference position, so
    mismatch positions can be called against a local consensus built from the
    ~54 tumor ref reads (no external reference genome is used).
  * checks whether the 4 alt reads share co-occurring mismatch positions with
    each other (systematic artifact signature) or with the ref-read consensus.
  * local window consensus purity / local error background.
No reference genome, no web, no annotation - reads only.
"""
import sys
import json
from collections import Counter, defaultdict

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS = "chr4", 46701463
REF, ALT = "C", "T"
VPOS0 = POS - 1
WINDOW = 60


def walk_read(read):
    """Yield (refpos, base) for M-op positions only (indels skipped)."""
    out = []
    refpos = read.reference_start
    qpos = 0
    for op, length in read.cigartuples or []:
        if op == 0:  # M
            for i in range(length):
                b = read.query_sequence[qpos + i]
                if b in "ACGT":
                    out.append((refpos + i, b))
            refpos += length
            qpos += length
        elif op in (2, 3, 4):  # D, N, S
            if op == 4:
                qpos += length
            else:
                refpos += length
        elif op in (1,):  # I
            qpos += length
        elif op in (5, 6):  # H, P
            pass
        else:
            refpos += length
    return out


def sample_features(opener):
    bam = opener()
    alt_reads, ref_reads = [], []
    for read in bam.fetch(CHROM, VPOS0 - WINDOW, POS + WINDOW):
        if read.is_unmapped or read.is_secondary or read.is_supplementary:
            continue
        if not (read.reference_start <= VPOS0 < (read.reference_end or 0)):
            continue
        pairs = walk_read(read)
        at_site = [b for r, b in pairs if r == VPOS0]
        if not at_site:
            continue
        base = at_site[0]
        if base == ALT:
            alt_reads.append((read, dict(pairs)))
        elif base == REF:
            ref_reads.append((read, dict(pairs)))
    bam.close()
    mate_info = [
        {"mate_start": read.next_reference_start,
         "proper_pair": read.is_proper_pair,
         "insert_size": read.template_length}
        for read, _ in alt_reads
    ]

    # local consensus from REF reads only, over the window
    consensus = {}
    coverage = Counter()
    pos_votes = defaultdict(Counter)
    for _, pairs in ref_reads:
        for r, b in pairs.items():
            if abs(r - VPOS0) <= WINDOW:
                pos_votes[r][b] += 1
                coverage[r] += 1
    for r, votes in pos_votes.items():
        consensus[r] = votes.most_common(1)[0][0]

    # consensus purity at variant site among ref reads (should be 100% C)
    variant_site_purity = pos_votes[VPOS0][REF] / max(1, coverage[VPOS0])

    # alt-read extra mismatches vs ref-read consensus
    alt_extra_mismatch_positions = []
    alt_extra_nm = []
    for read, pairs in alt_reads:
        mism = [r for r, b in pairs.items() if abs(r - VPOS0) <= WINDOW and r in consensus and consensus[r] != b and r != VPOS0]
        alt_extra_mismatch_positions.append(sorted(mism))
        alt_extra_nm.append(len(mism))
    # ref-read extra mismatch rate as background
    ref_extra_nm = []
    for read, pairs in ref_reads:
        mism = [r for r, b in pairs.items() if abs(r - VPOS0) <= WINDOW and r in consensus and consensus[r] != b and r != VPOS0]
        ref_extra_nm.append(len(mism))

    shared = Counter()
    for mlist in alt_extra_mismatch_positions:
        for r in mlist:
            shared[r] += 1
    shared_alt_positions = [[r, v] for r, v in shared.items() if v >= 2]

    # alt-read overlap/fragment info
    starts = sorted(set(r.reference_start for r, _ in alt_reads))
    mates = mate_info

    return {
        "total_reads_at_site": len(alt_reads) + len(ref_reads),
        "alt_reads": len(alt_reads),
        "ref_reads": len(ref_reads),
        "alt_read_names": [read.query_name for read, _ in alt_reads],
        "alt_fragment_starts": starts,
        "alt_distinct_starts": len(starts),
        "alt_mate_positions": mates,
        "variant_site_consensus_purity_among_ref_reads": round(variant_site_purity, 4),
        "alt_reads_extra_mismatches_vs_ref_consensus_per_read": alt_extra_nm,
        "alt_reads_extra_mismatch_positions": alt_extra_mismatch_positions,
        "positions_shared_by_2plus_alt_reads_outside_site": shared_alt_positions,
        "ref_reads_extra_mismatches_mean_per_read": round(sum(ref_extra_nm) / max(1, len(ref_extra_nm)), 3),
        "ref_reads_extra_mismatch_gt0_frac": round(
            sum(1 for x in ref_extra_nm if x > 0) / max(1, len(ref_extra_nm)), 4
        ),
    }


def bam_mate_pos_unused(read):
    return None


derived = {}
for sample, opener in (("tumor", open_tumor), ("normal", open_normal)):
    f = sample_features(opener)
    derived[sample] = f
    print(f"--- {sample} ---")
    for k, v in f.items():
        print(f"  {k}: {v}")

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0287/derived_features.json", "w") as fh:
    json.dump({"variant_id": "VAR0287", "chrom": CHROM, "pos": POS, "ref": REF, "alt": ALT, "derived": derived}, fh, indent=2)
print("WROTE derived_features.json")