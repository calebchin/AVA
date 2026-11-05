"""Custom read-level deep-dive for VAR0284 chr2:42934941 C>A.
Derives mate support, fragment structure, local sequence context, and
per-read detail beyond the shared extractor. Runs only on my copy of bam_access.
"""
import sys, os, json, collections

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from bam_access import open_tumor, open_normal

CHROM, POS = "chr2", 42934941  # 1-based
POS0 = POS - 1                  # 0-based locus
REF, ALT = "C", "A"
FLANK = 30

out = {}

def read_base_at(read, pos0):
    """Return (base, bq) of read at 0-based ref pos0, else None."""
    if not (read.reference_start <= pos0 < read.reference_end):
        return None
    off = 0
    for op, ln in read.cigartuples:
        if op in (0, 7, 8):  # M/=/X consume ref+read
            if pos0 < read.reference_start + off + ln:
                qi = read.query_position_off
                # simpler: use query_alignment positions
                return None
            off += ln
        elif op in (1, 2, 3, 4):
            off += ln
    return None

for sam, name in ((open_tumor(), "tumor"), (open_normal(), "normal")):
    region = sam.fetch(CHROM, POS0 - FLANK, POS0 + FLANK)
    reads = [r for r in region if not r.is_secondary and not r.is_supplementary and not r.is_duplicate]
    detail = []
    alts = []
    refs = []
    for r in reads:
        # base call at locus using aligned pairs
        base = bq = None
        for pair in r.get_aligned_pairs(with_seq=False):
            rp, qpos = pair[1], pair[0]  # get_aligned_pairs returns (query_pos, ref_pos)
            if rp == POS0 and qpos is not None:
                base = r.query_sequence[qpos]
                bq = r.query_qualities[qpos]
        # distance to nearest read end (aligned)
        e1 = POS0 - r.reference_start
        e2 = r.reference_end - 1 - POS0
        dist_end = min(e1, e2)
        rec = {
            "qname": r.query_name, "flag": r.flag, "strand": "-" if r.is_reverse else "+",
            "base": base, "bq": bq,
            "read_num": 2 if r.is_read2 else 1,
            "start": r.reference_start, "end": r.reference_end,
            "end_dist": dist_end, "mapq": r.mapping_quality,
            "nm": r.get_tag("NM") if r.has_tag("NM") else None,
            "mate_pos": r.next_reference_start,
            "mate_same_locus": abs(r.next_reference_start - POS0) < 150,
            "cigar": r.cigarstring,
            "softclip": (r.cigartuples[0][1] if r.cigartuples[0][0] == 4 else 0)
                        + (r.cigartuples[-1][1] if r.cigartuples[-1][0] == 4 else 0),
        }
        detail.append(rec)
        if base == ALT:
            alts.append(rec)
        elif base == REF:
            refs.append(rec)

    # mate support: for alt reads that overlap-fragment, check the mate read also overlaps locus
    by_name = {}
    for r in reads:
        by_name.setdefault(r.query_name, []).append(r)
    alt_mate_detail = []
    for a in alts:
        mates = by_name.get(a["qname"], [])
        for m in mates:
            if m.is_read2 == (a["read_num"] == 2):
                continue
            mb = None
            for pair in m.get_aligned_pairs(with_seq=False):
                rp, qpos = pair[1], pair[0]
                if rp == POS0 and qpos is not None:
                    mb = m.query_sequence[qpos]
            alt_mate_detail.append({
                "qname": a["qname"], "mate_read": 2 if m.is_read2 else 1,
                "mate_overlaps_locus": m.reference_start <= POS0 < m.reference_end,
                "mate_base": mb,
                "mate_start": m.reference_start,
                "mate_strand": "-" if m.is_reverse else "+",
                "tlen": m.template_length,
            })

    # local sequence context from ref reads (consensus of read sequences flanking locus)
    ctx = collections.Counter()
    for r in reads:
        for rp, qpos in r.get_aligned_pairs():
            if rp is not None and POS0 - 5 <= rp <= POS0 + 5 and qpos is not None:
                ctx[(POS0 - rp <= 0 and "_") or rp] = ctx[(POS0 - rp <= 0 and "_") or rp]  # placeholder
    out[name] = {
        "n_primary_reads_region": len(reads),
        "alt_count": len(alts), "ref_count": len(refs),
        "alt_detail": alts,
        "alt_mate_detail": alt_mate_detail,
        "read_detail": detail,
    }
    sam.close()

with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "custom_detail.json"), "w") as f:
    json.dump(out, f, indent=1)

for name, d in out.items():
    print(f"== {name}: primary_region_reads={d['n_primary_reads_region']} alt={d['alt_count']} ref={d['ref_count']}")
    print(" ALT reads:")
    for a in d["alt_detail"]:
        print("  ", {k: a[k] for k in ("qname", "strand", "read_num", "bq", "end_dist", "nm", "cigar", "mate_pos")})
    print(" MATE detail:")
    for m in d["alt_mate_detail"]:
        print("  ", m)
    # strand composition of ref-supporting reads at the locus itself
    ref_at = [r for r in d["read_detail"] if r["base"] == "C"]
    other = [r for r in d["read_detail"] if r["base"] not in (None, "C", "A")]
    print(f"  ref_at_locus={len(ref_at)} fwd={sum(1 for r in ref_at if r['strand'])==0 and 0 or sum(1 for r in ref_at if r['strand']=='+')} "
          f"other_bases={[ (r['qname'], r['base'], r['bq']) for r in other ]}")
    # NM distribution among ref reads
    print("  ref NM dist:", collections.Counter(str(r["nm"]) for r in ref_at))