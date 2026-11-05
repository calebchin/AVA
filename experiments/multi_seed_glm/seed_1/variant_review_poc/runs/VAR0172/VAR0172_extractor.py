"""VAR0172 custom read-level probe (copy/extension of extract_pileup_features.py).

Additional features beyond the shared extractor (reference sequence is derived
from the MD tag, since no fasta is attached to the BAM):
  * per-alt-read qname + mate info (same fragment? mate overlapping locus? mate base?)
  * overlapping-mate consent check (both mates' observed base at the locus)
  * per-read mismatches within +/-60bp of the locus, parsed from MD (ref base included)
  * NM/bq distributions of REF reads (context)
  * fragment grouping of alt reads by qname
"""
import sys, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr20", 54594713, "G", "A"
P0 = POS - 1

def parse_md(md):
    """Yield (ref_pos, ref_base) for mismatch positions in MD, starting at read ref_start."""
    out, i = [], 0
    num = ""
    it = 0
    while it < len(md):
        c = md[it]
        if c.isdigit():
            num += c; it += 1; continue
        if c == "^":
            it += 1
            while it < len(md) and md[it].isalpha():
                it += 1
            continue
        # single-letter mismatch(es) may appear consecutively
        while it < len(md) and md[it].isalpha() and md[it] != "^":
            pos = i + int(num) if num else i
            out.append((pos, c.upper()))
            i = pos + 1
            num = ""
            it += 1
        if num:
            i += int(num); num = ""
        continue
    return out

def base_at(read, pos0):
    for qpos, rpos in read.get_aligned_pairs(matches_only=True):
        if rpos == pos0:
            bq = read.query_qualities[qpos] if read.query_qualities else None
            return (read.query_sequence[qpos].upper() if read.query_sequence else None, bq)
    return None

def probe(sample_name, bam, window=60):
    res = {"sample": sample_name}
    reads_by_qname = {}
    region = []
    for read in bam.fetch(CHROM, P0 - 300, P0 + 300):
        if read.is_unmapped or read.is_secondary or read.is_supplementary or read.is_qcfail:
            continue
        reads_by_qname.setdefault(read.query_name, []).append(read)
        b = base_at(read, P0)
        if b and b[0]:
            region.append((read, b))
    res["depth_primary_nondup"] = sum(1 for r, b in region if not r.is_duplicate)
    res["calls"] = dict(collections.Counter(b[0] for r, b in region if not r.is_duplicate))

    ref_reads = [(r, b) for r, b in region if not r.is_duplicate and b[0] == REF]
    alt_reads = [(r, b) for r, b in region if not r.is_duplicate and b[0] == ALT]
    oth_reads = [(r, b) for r, b in region if not r.is_duplicate and b[0] not in (REF, ALT)]

    ref_nm = sorted(r.get_tag("NM") for r, _ in ref_reads if r.has_tag("NM"))
    res["ref_nm"] = {"n": len(ref_nm), "min": ref_nm[0] if ref_nm else None,
                     "median": ref_nm[len(ref_nm)//2] if ref_nm else None,
                     "max": ref_nm[-1] if ref_nm else None,
                     "mean": round(sum(ref_nm)/len(ref_nm), 2) if ref_nm else None}
    ref_bqs = sorted(b[1] for _, b in ref_reads if b[1] is not None)
    res["ref_bq"] = {"n": len(ref_bqs), "median": ref_bqs[len(ref_bqs)//2] if ref_bqs else None,
                     "frac_lt30": round(sum(1 for q in ref_bqs if q < 30)/len(ref_bqs), 3) if ref_bqs else None}

    def mismatches_in_window(read, w=window):
        md = read.get_tag("MD") if read.has_tag("MD") else None
        if not md:
            return None
        pairs = {rpos: qpos for qpos, rpos in read.get_aligned_pairs(matches_only=True)}
        out = []
        for rpos0, rb in parse_md(md):
            rpos_abs = read.reference_start + rpos0
            if abs(rpos_abs - P0) <= w:
                qpos = pairs.get(rpos_abs)
                bq = read.query_qualities[qpos] if (qpos is not None and read.query_qualities) else None
                qb = read.query_sequence[qpos].upper() if (qpos is not None and read.query_sequence) else None
                out.append({"d": rpos_abs - P0, "ref": rb, "read": qb, "bq": bq})
        return out

    detail = []
    for r, b in alt_reads + oth_reads:
        d = {"base": b[0], "bq": b[1], "qname": r.query_name, "strand": "-" if r.is_reverse else "+",
             "mq": r.mapping_quality, "nm": r.get_tag("NM") if r.has_tag("NM") else None,
             "start": r.reference_start,
             "from_start": P0 - r.reference_start, "to_end": (r.reference_end or 0) - P0 - 1,
             "dup": r.is_duplicate, "md_window": mismatches_in_window(r),
             "mate": {"present": False, "base": None, "bq": None}}
        for m in reads_by_qname.get(r.query_name, []):
            if m.reference_start == r.reference_start and m.is_reverse == r.is_reverse:
                continue
            mb = base_at(m, P0)
            if mb and mb[0]:
                d["mate"] = {"present": True, "base": mb[0], "bq": mb[1],
                             "md_window_count": (len(mismatches_in_window(m) or [])
                                                 if m.has_tag("MD") else None)}
        detail.append(d)
    res["alt_and_other_detail"] = detail
    res["alt_fragments"] = sorted(set(r.query_name for r, _ in alt_reads))
    frag_obs = []
    for qn in res["alt_fragments"]:
        obs = []
        for read in reads_by_qname.get(qn, []):
            bb = base_at(read, P0)
            if bb and bb[0]:
                obs.append({"read": 1 if read.is_read1 else 2, "base": bb[0], "bq": bb[1],
                            "rev": read.is_reverse, "start": read.reference_start})
        frag_obs.append({"qname": qn, "observations": obs})
    res["alt_fragment_locus_observations"] = frag_obs
    return res

OUT = {s: probe(s, (open_tumor if s == "tumor" else open_normal)()) for s in ("tumor", "normal")}
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0172/custom_probe.json", "w") as f:
    json.dump(OUT, f, indent=1)

for s in ("tumor", "normal"):
    r = OUT[s]
    print(f"== {s}: depth={r['depth_primary_nondup']} calls={r['calls']} alt_fragments={len(r['alt_fragments'])}")
    print(f"   ref_nm={r['ref_nm']} ref_bq={r['ref_bq']}")
    for d in r["alt_and_other_detail"]:
        print("   ", json.dumps(d))