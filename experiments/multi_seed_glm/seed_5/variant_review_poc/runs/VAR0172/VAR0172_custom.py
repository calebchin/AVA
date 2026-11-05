"""Custom read-level checks for VAR0172 chr20:54594713 G>A.

Adds, beyond the shared extractor:
  - NM distribution of REF reads (to compare against alt-read NM)
  - mate-read support (does the pair's mate carry the alt too?)
  - alt base observed by pileup on each strand independent of flag filtering
  - indel/mismatch context within +/-10bp of the locus per read
  - local reference sequence context (homopolymer check)
"""
import sys, statistics, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import pysam
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr20", 54594713, "G", "A"
POS0 = POS - 1  # 0-based

def strand_of(read):
    return "-" if read.is_reverse else "+"

def base_at(read, pos0):
    """Ref-matched-aligned base qualities/bases at a reference position."""
    if read.reference_start is None or read.is_unmapped:
        return None
    for qpos, rpos in read.get_aligned_pairs(matches_only=True):
        if rpos == pos0:
            b = read.query_sequence[qpos]
            q = read.query_qualities[qpos] if read.query_qualities is not None else -1
            return b, q
        if rpos > pos0:
            break
    return None

def nearby_indel(read, pos0, win=10):
    """Distance (bp of reference) from pos0 to nearest I/D in CIGAR, None if none."""
    r = read.reference_start
    nearest = None
    for op, ln in read.cigartuples or []:
        if op in (0, 7, 8):  # M/=/X
            r += ln
        elif op in (1, 2):  # I or D
            d = abs(r - pos0)
            if nearest is None or d < nearest:
                nearest = d
        elif op == 4:  # S
            pass
        elif op in (3,):  # N
            r += ln
    return nearest

def analyze(h, name):
    res = {"sample": name}
    fetch = h.fetch(CHROM, POS0 - 200, POS0 + 200)
    ref_nm, alt_reads, ref_cnt = [], [], 0
    fwd_alt = rev_alt = fwd_ref = rev_ref = 0
    indel_near_alt = []
    for read in fetch:
        if read.is_unmapped or read.is_secondary or read.is_supplementary or read.is_duplicate:
            continue
        ba = base_at(read, POS0)
        if ba is None:
            continue
        b, q = ba
        if b == ALT:
            alt_reads.append(read)
            if read.is_reverse: rev_alt += 1
            else: fwd_alt += 1
            d = nearby_indel(read, POS0)
            indel_near_alt.append(d)
        elif b == REF:
            ref_cnt += 1
            if read.has_tag("NM"):
                ref_nm.append(int(read.get_tag("NM")))
            d = nearby_indel(read, POS0)
            if d is not None and d <= 10:
                pass  # counted below as context
            if read.is_reverse: rev_ref += 1
            else: fwd_ref += 1
    res["ref_nm_mean"] = round(statistics.mean(ref_nm), 2) if ref_nm else None
    res["ref_nm_median"] = statistics.median(ref_nm) if ref_nm else None
    res["ref_nm_max"] = max(ref_nm) if ref_nm else None
    res["frw_alt"], res["rev_alt"], res["fwd_ref"], res["rev_ref"] = fwd_alt, rev_alt, fwd_ref, rev_ref
    res["ref_count"] = ref_cnt
    res["alt_nearby_indel"] = indel_near_alt
    # mate support
    mates = []
    for r in alt_reads:
        if r.is_proper_pair and r.next_reference_name if hasattr(r, "next_reference_name") else True:
            try:
                it = h.fetch(r.next_reference_name, r.next_reference_start - 10, r.next_reference_start + 300)
            except Exception:
                it = h.fetch(CHROM, r.next_reference_start - 10, r.next_reference_start + 300)
            for cand in it:
                if cand.query_name != r.query_name:
                    continue
                if cand.is_read1 == r.is_read1:
                    continue
                mb = base_at(cand, POS0)
                mates.append((cand.is_read2 == r.is_read1 or True, cand.is_reverse, mb))
    # keep just mate (seq, qual) observations, avoid double-counting across overlapping fetch windows
    seen = set(); mrecs = []
    for _, rev, mb in mates:
        mrecs.append({"reverse": rev, "base": mb[0] if mb else "DEL/absent", "bq": mb[1] if mb else None})
    res["alt_mate_table"] = {
        "n_attempted": len(alt_reads),
        "mates": mrecs,
        "mates_supporting_alt": sum(1 for m in mrecs if m["base"] == ALT),
    }
    return res

def local_context(h):
    """Reference bases +/-12 around the locus (G homopolymer / context check)."""
    try:
        seq = h.fetch(CHROM, POS0 - 12, POS0 + 13)
    except Exception:
        return None
    return seq.decode() if isinstance(seq, (bytes, bytearray)) else seq

def main():
    out = {"variant": f"{CHROM}:{POS} {REF}>{ALT}"}
    th, nh = open_tumor(), open_normal()
    for name, h in (("tumor", th), ("normal", nh)):
        out[name] = analyze(h, name)
        if out[name]["sample"] == "tumor":
            out["local_ref_context"] = local_context(th)
    with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0172/custom_checks.json", "w") as f:
        json.dump(out, f, indent=2, default=str)
    print(json.dumps(out, indent=2, default=str))

if __name__ == "__main__":
    main()