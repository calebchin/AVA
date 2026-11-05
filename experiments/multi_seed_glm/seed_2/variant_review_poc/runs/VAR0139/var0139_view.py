"""VAR0139 custom read-level views v2 -- uses MD tags (no external ref available).
Reads the MD:Z and CIGAR of each primary read to reconstruct per-base mismatches.
"""
import sys, re
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS = "chr1", 151033065
ZPOS = POS - 1

def md_mismatches(read):
    """Return list of (ref_pos_0based, ref_base, read_base, bq) for mismatches per MD tag."""
    md = read.get_tag("MD") if read.has_tag("MD") else None
    out = []
    if md is None:
        return None
    rp = read.reference_start
    qi = 0
    i = 0
    num = re.compile(r"\d+")
    for m in re.finditer(r"\d+|[ACGTNacgtn]|\^[ACGTNacgtn]+", md):
        tok = m.group(0)
        if tok.isdigit():
            rp += int(tok); qi += int(tok)
        elif tok.startswith("^"):
            rp += len(tok) - 1
        else:  # single mismatched ref base
            # walk past any cigar indel alignment between current rp and qi
            # (MD assumes M-like blocks; indels make this approximate -- handled below)
            out.append((rp, tok.upper(), read.query_sequence[qi].upper(), read.query_qualities[qi]))
            rp += 1; qi += 1
    return out

def query_index_at(read, zpos):
    """0-based query index aligned to reference zpos, walking the CIGAR; None if gap."""
    rp = read.reference_start; qi = 0
    for op, ln in (read.cigartuples or []):
        if op in (0, 7, 8):
            if rp <= zpos < rp + ln:
                return qi + (zpos - rp)
            rp += ln; qi += ln
        elif op == 1:
            qi += ln
        elif op in (2, 3):
            rp += ln
        elif op == 4:
            qi += ln
        elif op == 5:
            pass
    return None

def main():
    for sample, opener in (("TUMOR", open_tumor), ("NORMAL", open_normal)):
        bam = opener()
        print(f"===== {sample} =====")
        reads = [r for r in bam.fetch(CHROM, ZPOS, ZPOS + 1)
                 if not (r.is_duplicate or r.is_secondary or r.is_supplementary)]
        nms = sorted((r.get_tag("NM") if r.has_tag("NM") else -1) for r in reads)
        from collections import Counter
        print(f"primary reads: {len(reads)}; NM histogram: {dict(Counter(nms))}")
        md_avail = sum(1 for r in reads if r.has_tag("MD"))
        print(f"reads with MD tag: {md_avail}")
        # per-position mismatch counts across the window from all reads
        from collections import defaultdict
        mismatch_by_pos = defaultdict(int)
        for r in reads:
            mm = md_mismatches(r)
            if mm:
                for (rp, rb, qb, bq) in mm:
                    if START <= rp + 1 <= END:
                        mismatch_by_pos[rp + 1] += 1
        # alt read detail
        for r in reads:
            qi = query_index_at(r, ZPOS)
            if qi is None:
                continue
            qb = r.query_sequence[qi].upper(); qbk = r.query_qualities[qi]
            if qb == "C":
                print(f"\nALT read {r.query_name}: flag={r.flag} strand={'-' if r.is_reverse else '+'} mapq={r.mapping_quality} bq={qbk} refstart={r.reference_start+1} refend={r.reference_end} cig={r.cigar} NM={r.get_tag('NM') if r.has_tag('NM') else '?'}")
                print(f"  dist_to_5p_read={POS - r.reference_start}, dist_to_3p_read={r.reference_end - POS} (read orientation {'rev' if r.is_reverse else 'fwd'})")
                mm = md_mismatches(r)
                if mm is not None:
                    print(f"  mismatch count from MD: {len(mm)} (NM tag said {r.get_tag('NM') if r.has_tag('NM') else '?'})")
                    print("  mismatch positions 1-based (ref,read,BQ):")
                    for (rp, rb, qb2, bq2) in mm:
                        print(f"    {rp+1} {rb}>{qb2} BQ={bq2}")
                else:
                    print("  no MD tag")
                print(f"  mate info: mate_start/pos={r.next_reference_start+1} tlen={r.template_length} proper_pair={r.is_proper_pair}")
        # neighborhood: all non-ref/other observations
        print("\n-- neighborhood mismatches observed in window 151033040-151033090 (pos: list of ref>read) --")
        for p in sorted(mismatch_by_pos):
            print(f"  {p}: {mismatch_by_pos[p]} mismatching reads")
        bam.close()

START, END = 151033040, 151033091

if __name__ == "__main__":
    main()