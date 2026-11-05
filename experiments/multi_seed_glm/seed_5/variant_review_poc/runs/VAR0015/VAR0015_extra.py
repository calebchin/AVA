"""Extra read-level features for VAR0015 chr20:63405816 G>A.
Derived features:
 - ref-read NM distribution (to compare against alt-read NM)
 - local sequence context from reads covering the site (-10..+10 around pos)
 - base counts +/- 5bp window (look for a nearby cofired variant / miscoding cluster)
 - indel (I/D/CIGAR ops) presence within +/-5bp of the site among covering reads
 - per-read alignment start/end spread (fragment-start diversity), insert-size sanity
 - counts of reads whose mate is at another position? skip.
Run with -I from the VAR0015 directory.
"""
import sys, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
import pysam

CHROM, POS = "chr20", 63405816            # 1-based
P0 = POS - 1                              # 0-based index of the variant base
W = 5                                     # bp window around variant used for window counts

def analyze(path, fh):
    out = {"file": path}
    pile = fh.pileup(CHROM, POS - 200, POS + 200, stepper="samtools",
                     min_base_quality=0, min_mapping_quality=0, max_depth=10000)
    # iterate pileups, find the column at P0
    ref_f = pysam.FastaFile  # not available; derive context purely from reads
    col = None
    for p in pile:
        if p.reference_pos == P0:
            col = p
            break
    if col is None:
        out["error"] = "no pileup column at position"
        return out
    ref_counts = collections.Counter()
    win_counts = collections.Counter()          # (offset, base) -> count
    win_indel_reads = set()
    ref_nm = collections.Counter()
    alt_read_names = []
    read_starts = collections.Counter()
    nreads = 0
    for pr in col.pileups:
        r = pr.alignment
        if r.is_unmapped or r.is_secondary or r.is_supplementary:
            continue
        nreads += 1
        base = None
        if pr.query_position is not None:
            base = r.query_sequence[pr.query_position]
            bq = r.query_qualities[pr.query_position]
            ref_counts[base] += 1
            # window offsets
            qs, refpos = pr.query_position, r.reference_start
            # walk CIGAR to map offsets near the site
            # simple: use query positions around query_position via aligned_pairs-free approach
            for off in range(-W, W + 1):
                qp = pr.query_position + off
                if 0 <= qp < len(r.query_sequence):
                    win_counts[(off, r.query_sequence[qp])] += 1
            alt_read_names.append((r.query_name, base, bq, r.mapping_quality,
                                   r.is_reverse, r.query_name.startswith("")))
        read_starts[(r.reference_start, r.next_reference_start)] += 1
    # NM via get_tag
    for pr in col.pileups:
        r = pr.alignment
        if r.is_unmapped or r.is_secondary or r.is_supplementary:
            continue
        try:
            nm = r.get_tag("NM")
        except KeyError:
            nm = -1
        base = r.query_sequence[pr.query_position] if pr.query_position is not None else None
        if base == "A":
            ref_nm["alt_nm_%d" % nm] += 1
        else:
            ref_nm["ref_nm_%d" % nm] += 1
    out["nreads_col"] = nreads
    out["base_counts"] = dict(ref_counts)
    out["ref_nm_dist"] = dict(ref_nm)
    out["window_counts"] = {"%+d_%s" % (o, b): c for (o, b), c in sorted(win_counts.items())}
    out["frag_start_span"] = sorted(set(rs for rs, _ in read_starts))
    out["n_distinct_frag_starts"] = len(read_starts)
    out["top_frag_starts"] = read_starts.most_common(5)
    return out

def main():
    res = {}
    for name, opener in (("tumor", open_tumor), ("normal", open_normal)):
        fh = opener()
        res[name] = analyze(name, fh)
        fh.close()
    with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0015/extra_features.json", "w") as f:
        json.dump(res, f, indent=1)
    print(json.dumps(res, indent=1))

if __name__ == "__main__":
    main()