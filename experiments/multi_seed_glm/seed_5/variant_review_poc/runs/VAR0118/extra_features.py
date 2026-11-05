"""VAR0118 supplementary read-level analysis (my own copy; adds features the shared
extractor does not compute). Run with: python -I extra_features.py > extra.json"""
import json, sys, statistics
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
import pysam

CHROM, POS, REF, ALT = "chr7", 77064413, "G", "A"   # 1-based
P0 = POS - 1  # 0-based
WIN = 60

def read_stats(path_pos=None):
    pass

def analyze(bam_path_pos=None, sample_name="", fetcher=None):
    res = {}
    bam = fetcher()
    # context bases around the locus from the reads
    # 1) alt/base mismatch profiles
    alt_reads, ref_reads = [], []
    fwd_alt, fwd_ref_bq = [], []
    context_fwd = {}   # base counts at POS among fwd reads
    context_rev = {}
    nm_ref, nm_alt = [], []
    neighbors = {}  # any position in +/-WIN with alt-like signal
    ref_seq = None
    for read in bam.fetch(CHROM, P0 - WIN, P0 + WIN):
        if read.is_duplicate or read.is_secondary or read.is_supplementary or read.is_unmapped:
            continue
        seq = read.query_sequence
        if seq is None:
            continue
        refpos = read.get_reference_positions(full_length=True)
        qpos = None
        for i, rp in enumerate(refpos):
            if rp == P0:
                qpos = i
                break
        if qpos is None or read.query_qualities is None:
            continue
        base = seq[qpos].upper()
        bq = read.query_qualities[qpos]
        strand = "-" if read.is_reverse else "+"
        if ref_seq is None:
            # reference base from a ref read
            ref_seq = base
        if base == ALT:
            alt_reads.append(read)
            nm_alt.append(read.get_tag("NM") if read.has_tag("NM") else None)
            if strand == "+":
                fwd_alt.append(bq)
        elif base == REF:
            ref_reads.append(read)
            nm_ref.append(read.get_tag("NM") if read.has_tag("NM") else None)
            (context_fwd if strand == "+" else context_rev)[str(bq)] = context_fwd.get(str(bq), 0) + 1
            if strand == "+":
                fwd_ref_bq.append(bq)
    res["fwd_ref_count"] = len(fwd_ref_bq)
    res["fwd_ref_bq_median"] = statistics.median(fwd_ref_bq) if fwd_ref_bq else None
    res["fwd_alt_count"] = len(fwd_alt)
    res["fwd_alt_bq"] = fwd_alt
    res["nm_ref"] = {"n": len(nm_ref), "median": statistics.median(nm_ref) if nm_ref and all(x is not None for x in nm_ref) else None,
                     "mean": round(sum(nm_ref)/len(nm_ref), 2) if nm_ref and all(x is not None for x in nm_ref) else None}
    res["nm_alt"] = {"n": len(nm_alt), "median": statistics.median(nm_alt) if nm_alt and all(x is not None for x in nm_alt) else None,
                     "mean": round(sum(nm_alt)/len(nm_alt), 2) if nm_alt and all(x is not None for x in nm_alt) else None}
    # per-alt-read detail: mismatch offsets relative to read, plus mate support
    detail = []
    for r in alt_reads:
        rp = r.get_reference_positions(full_length=True)
        seq = r.query_sequence
        q = r.query_qualities
        mism = []
        for i, p in enumerate(rp):
            if p is not None and seq[i]:
                mism.append((p, seq[i].upper(), q[i]))
        # mismatch offsets relative to variant qposition
        vidx = None
        for i, p in enumerate(rp):
            if p == P0:
                vidx = i
        off = [(p - P0, b) for (p, b, _q) in mism if p != P0 and b != "N"]
        detail.append({
            "name": r.query_name,
            "strand": "-" if r.is_reverse else "+",
            "mq": r.mapping_quality,
            "bq_at_var": q[vidx],
            "end_dist": min(vidx, len(rp) - 1 - vidx),
            "read_len": len(rp),
            "nm": r.get_tag("NM") if r.has_tag("NM") else None,
            "other_mismatch_offsets": sorted(off)[:10],
            "mate_rev": None,
            "mate_pos": None,
        })
        try:
            mate = bam.mate(r)
            if mate is not None and not mate.is_unmapped:
                detail[-1]["mate_rev"] = bool(mate.is_reverse)
                detail[-1]["mate_pos"] = mate.reference_start + 1
        except (ValueError, OSError):
            pass
    res["alt_read_detail"] = detail
    # indels near locus among overlapping reads (CIGAR at the locus)
    indel_reads = 0
    near_indel = 0
    for read in bam.fetch(CHROM, P0 - 10, P0 + 11):
        if read.is_unmapped or read.is_secondary or read.is_supplementary:
            continue
        for (op, ln) in read.cigartuples or []:
            if op in (1, 2):
                near_indel += 1
    res["indel_cigar_ops_within_10bp"] = near_indel
    # neighbor alt signal: count non-ref bases at each nearby position
    from collections import Counter
    nb = {}
    for off in range(-WIN, WIN + 1):
        if off == 0:
            continue
        p = P0 + off
        c = Counter()
        for read in bam.fetch(CHROM, p, p + 1):
            if read.is_unmapped or read.is_secondary or read.is_supplementary or read.is_duplicate:
                continue
            rp = read.get_reference_positions(full_length=True)
            for i, pr in enumerate(rp):
                if pr == p:
                    c[read.query_sequence[i].upper()] += 1
                    break
        tot = sum(c.values())
        if tot >= 10:
            top = c.most_common()
            if top and not top[0][0] in ("G",):
                nb[off] = {"n": tot, "counts": dict(c)}
            elif len(top) > 1 and top[1][0] != "G" and top[1][1] / tot > 0.1:
                nb[off] = {"n": tot, "counts": dict(c)}
    res["neighbor_nonref_positions"] = {str(k): v for k, v in nb.items()}
    bam.close()
    return res

out = {"tumor": analyze(fetcher=open_tumor, sample_name="tumor"),
       "normal": analyze(fetcher=open_normal, sample_name="normal")}
print(json.dumps(out, indent=1, default=str))