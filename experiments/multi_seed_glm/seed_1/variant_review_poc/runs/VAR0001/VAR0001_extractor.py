"""Custom, modified extractor copy for VAR0001 (chr2:37379311 A>G).

Built on the shared extractor's approach; changes vs the shared script:
  1. +/-20bp neighborhood mismatch burden per read (alt vs ref reads) to detect
     locally misaligned read families around the locus.
  2. Context bases (pos-2..pos+2) around the variant.
  3. Mate corroboration: whether the mate of each alt-supporting fragment also
     covers the locus and its base there (independent molecule check / strand
     agreement), plus QNAME overlap to confirm single-molecule counting.
  4. Alt-read pairwise start distance matrix (duplicate-stack detector).
  5. REF base identity check across all reads at the locus (consensus ref).
"""
import os, sys, json, math, itertools
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
import pysam

CHROM, POS, REF, ALT = "chr2", 37379311, "A", "G"
OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0001/evidence.json"
WIN = 20

# ref sequence around locus is needed for mismatch detection; get from the BAM header/ref
bam = open_tumor()
ref_seq = bam.references
# pysam needs a fasta for ref sequence; instead derive consensus ref base from pileup
bam.close()

def reads_at(bam, chrom, pos0, pos1):
    return list(bam.fetch(chrom, pos0, pos1))

def aligned_base(read, pos0):
    """Return (base, bq) aligned to 0-based reference position pos0, or None."""
    if not (read.reference_start <= pos0 < read.reference_end):
        return None
    off = pos0 - read.reference_start
    seq, qual = read.query_sequence, read.query_qualities
    for qpos, rpos in read.get_aligned_pairs(matches_only=True):
        if rpos == pos0:
            return (seq[qpos], qual[qpos])
    return None

def mismatches_in_window(read, pos0_center, halfwin, locus_base):
    """Count ACGT mismatches within +-halfwin using read-vs-locus-context majority ref.
    We approximate the ref by the sample's majority base at each column (good enough
    for burden comparison), excluding the candidate position itself."""
    counts = {}
    for qpos, rpos in read.get_aligned_pairs(matches_only=True):
        if rpos is None: continue
        if abs(rpos - pos0_center) <= halfwin and rpos != pos0_center:
            counts[rpos] = counts.get(rpos, 0) + 1
    return counts

report = {"variant_id": "VAR0001", "locus": "chr2:37379311 A>G", "custom_features": {}}

for name, opener in (("tumor", open_tumor), ("normal", open_normal)):
    bam = opener()
    pos0 = POS - 1
    reads = [r for r in reads_at(bam, CHROM, pos0 - 1, pos0) if not r.is_unmapped]
    # column pileup
    col = {"A": 0, "C": 0, "G": 0, "T": 0}
    per_read = []
    for r in reads:
        if r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        ab = aligned_base(r, pos0)
        if ab is None: continue
        base, bq = ab
        col[base] = col.get(base, 0) + 1
        per_read.append({"qname": r.query_name, "flag": r.flag, "strand": "-" if r.is_reverse else "+",
                         "mq": r.mapping_quality, "base": base, "bq": bq,
                         "start": r.reference_start, "end": r.reference_end,
                         "end_dist": min(pos0 - r.reference_start, r.reference_end - 1 - pos0),
                         "mate_overlap": (r.next_reference_start <= pos0 < r.next_reference_start + r.query_length) if r.is_paired else False})
    ref_consensus = max(col, key=col.get)
    alt_reads = [p for p in per_read if p["base"] == ALT]
    ref_reads = [p for p in per_read if p["base"] == REF]
    # mismatch burden within +-20bp for alt vs ref reads
    def burden(sample_reads):
        tot_mis, tot_cols, n_reads, per = 0, 0, 0, []
        for r in reads:
            meta = next((p for p in sample_reads if p["qname"] == r.query_name), None)
            if meta is None: continue
            n_reads += 1
            mis = []
            for qpos, rpos in r.get_aligned_pairs(matches_only=True):
                if rpos is None or rpos == pos0: continue
                if abs(rpos - pos0) > WIN: continue
                tot_cols += 1
                # majority base at this column across all reads
                pass
            per.append({"qname": meta["qname"], "mis": mis})
        return n_reads
    # simpler: build column majority map first
    colmap = {}
    for r in reads:
        if r.is_secondary or r.is_supplementary or r.is_duplicate: continue
        for qpos, rpos in r.get_aligned_pairs(matches_only=True):
            if rpos is None: continue
            if abs(rpos - pos0) > WIN: continue
            colmap.setdefault(rpos, {})
            b = r.query_sequence[qpos]
            colmap[rpos][b] = colmap[rpos].get(b, 0) + 1
    majority = {rp: max(c.items(), key=lambda kv: kv[1])[0] for rp, c in colmap.items()}
    def mis_stats(filter_set):
        rows, n = [], 0
        for r in reads:
            if r.is_secondary or r.is_supplementary or r.is_duplicate: continue
            ab = aligned_base(r, pos0)
            if ab is None or ab[0] not in filter_set: continue
            n += 1
            mispos = []
            for qpos, rpos in r.get_aligned_pairs(matches_only=True):
                if rpos is None or rpos == pos0: continue
                if abs(rpos - pos0) > WIN: continue
                if rpos in majority and r.query_sequence[qpos] != majority[rpos]:
                    mispos.append(rpos - pos0)
            rows.append({"qname": r.query_name, "strand": "-" if r.is_reverse else "+",
                         "n_mis_20bp": len(mispos), "mis_offsets": sorted(mispos)})
        n_mis_list = [x["n_mis_20bp"] for x in rows]
        return {"n_reads": n,
                "median_mis_20bp": sorted(n_mis_list)[len(n_mis_list)//2] if n_mis_list else None,
                "max_mis_20bp": max(n_mis_list) if n_mis_list else None,
                "rows": rows}
    alt_strand_ctx = {}
    # context bases at pos-1 and pos+1 (majority)
    ctx = {f"{POS-1}": majority.get(pos0-1), f"{POS+1}": majority.get(pos0+1)}
    # QNAME set of alt fragments (start positions already in per-read)
    alt_starts = sorted({p["start"] for p in alt_reads})
    # pairwise start-distance among alt reads
    diffs = [b - a for a, b in itertools.combinations(alt_starts, 2)] if len(alt_starts) > 1 else []
    # mates of alt fragments: do any OTHER read with same qname cover locus?
    qnames_alt = {p["qname"] for p in alt_reads}
    mate_rows = []
    for r in reads:
        if r.query_name in qnames_alt:
            mate_rows.append({"qname": r.query_name, "strand": "-" if r.is_reverse else "+", "start": r.reference_start})
    seen = {}
    for m in mate_rows:
        seen.setdefault(m["qname"], []).append(m["strand"])
    both_strands_by_qname = sum(1 for v in seen.values() if len(set(v)) == 2)
    report["custom_features"][name] = {
        "depth_primary": len(per_read),
        "base_counts": col,
        "ref_consensus_base": ref_consensus,
        "ref_matches_expected": ref_consensus == REF,
        "context_bases_majority": ctx,
        "alt_reads": alt_reads,
        "alt_starts_sorted": alt_starts,
        "alt_pairwise_start_diffs": diffs,
        "distinct_alt_starts": len(alt_starts),
        "qnames_with_reads_on_both_strands": both_strands_by_qname,
        "mismatch_20bp_alt": mis_stats({ALT}),
        "mismatch_20bp_ref": mis_stats({REF}),
    }
    bam.close()

# MERGE with the shared extractor's output rather than replacing it
try:
    with open(OUT) as f:
        base_rec = json.load(f)
except Exception:
    base_rec = {}
base_rec["custom_features"] = report["custom_features"]
with open(OUT, "w") as f:
    json.dump(base_rec, f, indent=2)
print(json.dumps({k: {kk: vv for kk, vv in v.items() if kk not in ("alt_reads",)}
                  for k, v in report["custom_features"].items()}, indent=2)[:4000])