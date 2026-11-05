import sys, statistics
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS = "chr22", 24192915  # 1-based

def collect(bam, label):
    reads = []
    for r in bam.fetch(CHROM, POS - 1, POS):
        if r.is_unmapped or r.is_secondary or r.is_supplementary:
            continue
        reads.append(r)
    print(f"=== {label}: {len(reads)} primary reads ===")
    # read lengths
    lens = [r.query_length for r in reads]
    print("read len: min/med/max", min(lens), statistics.median(lens), max(lens))
    ref_nm, alt_reads = [], []
    for r in reads:
        seq = r.query_sequence
        qual = r.query_qualities
        # query pos of this base
        qpos = r.get_reference_positions(full_length=True)
        base = None
        for q, p in enumerate(qpos):
            if p == POS - 1:
                base = (q, seq[q], qual[q])
                break
        nm = r.get_tag("NM") if r.has_tag("NM") else None
        info = dict(start=r.reference_start, strand="+" if not r.is_reverse else "-",
                    base=base, nm=nm, mapq=r.mapping_quality, length=r.query_length,
                    dup=r.is_duplicate, mate_start=None)
        if base and base[1] not in ("G",):
            alt_reads.append(info)
        else:
            ref_nm.append(nm if nm is not None else -1)
    print("ref NM distribution:", sorted(ref_nm))
    print("ALT (non-G) reads:")
    for a in alt_reads:
        print("  ", a)
    # mismatch (NM) distribution split: how many ref reads have NM>=2 (for context)
    import collections
    print("ref NM counts:", collections.Counter(ref_nm))
    # mismatch positions of alt reads
    for a in alt_reads:
        for r in reads:
            if r.reference_start == a["start"] and ("+" if not r.is_reverse else "-") == a["strand"]:
                mp = r.get_aligned_pairs(matches_only=True)
                mm = [(p, r.query_sequence[q], r.query_qualities[q]) for q, p in mp
                      if r.query_sequence[q] != "N"]
    # print per-mismatch details for alt reads: all mismatch positions wrt reference positions
    print("mismatch detail for alt reads:")
    seen = set()
    for a in alt_reads:
        key = (a["start"], a["strand"], a["base"][0])
        if key in seen:
            continue
        seen.add(key)
        for r in reads:
            if r.reference_start == a["start"] and ("+" if not r.is_reverse else "-") == a["strand"] and r.is_duplicate == a["dup"]:
                mism = []
                for q, p in r.get_aligned_pairs(matches_only=True):
                    b = r.query_sequence[q]
                    bq = r.query_qualities[q]
                    # need reference base; approximate by counting only mismatches away from pileup ref G/T
                    mism.append((p + 1, b, bq))
                break
    return reads

def ref_base_consensus(reads, pos):
    import collections
    c = collections.Counter()
    for r in reads:
        for q, p in r.get_aligned_pairs(matches_only=True):
            if p == pos - 1:
                c[r.query_sequence[q]] += 1
    return c

t = open_tumor()
tr = collect(t, "TUMOR")
n = open_normal()
nr = collect(n, "NORMAL")

def mm_detail(bam, pos, label):
    reads = [r for r in bam.fetch(CHROM, POS - 1, POS)
             if not r.is_unmapped and not r.is_secondary and not r.is_supplementary]
    # reference consensus at each position covered, to count true mismatches per read
    import collections
    from functools import lru_cache
    cons = {}
    for r in reads:
        for q, p in r.get_aligned_pairs(matches_only=True):
            cons.setdefault(p, collections.Counter())[r.query_sequence[q]] += 1
    cons = {p: c.most_common(1)[0][0] for p, c in cons.items()}
    print(f"--- {label} mismatch detail (positions where read != consensus) ---")
    for r in reads:
        c = collections.Counter()
        for q, p in r.get_aligned_pairs(matches_only=True):
            b = r.query_sequence[q]
            if cons.get(p) and b != cons[p]:
                c[(p + 1, b, r.query_qualities[q])] += 1
        is_alt = False
        for q, p in r.get_aligned_pairs(matches_only=True):
            if p == POS - 1 and r.query_sequence[q] != "G":
                is_alt = True
        if is_alt:
            print("ALT read start", r.reference_start, "NM", r.get_tag("NM") if r.has_tag("NM") else None,
                  "mismatches vs consensus:", sorted(c.keys()))

mm_detail(t, POS, "TUMOR")