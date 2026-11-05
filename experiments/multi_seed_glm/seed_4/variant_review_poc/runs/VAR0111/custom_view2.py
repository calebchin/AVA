"""Round 2: MD-tag based mismatch context + mate/fragment analysis for VAR0111."""
import sys, collections, re
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
import pysam
pysam.set_verbosity(0)

CHROM, POS = "chr1", 28190250
P0 = POS - 1
ALT = "A"

def md_positions(read):
    """set of 0-based ref positions where read mismatches reference, from MD tag."""
    md = None
    try:
        md = read.get_tag("MD") if read.has_tag("MD") else None
    except Exception:
        md = None
    if md is None:
        return None
    out = set()
    rp = read.reference_start
    for num, op in re.findall(r"(\d+)([A-Z]|\^[A-Z]+)", str(md)):
        n = int(num)
        if op == "^":
            rp += n  # deletion, skip
        else:
            for ch in op:
                out.add(rp)
                rp += 1
            # careful: numbers before letters handled by regex; letters consume ref bases
    return out

def analyze(sample):
    bf = open_tumor() if sample == "tumor" else open_normal()
    print("=" * 30, sample.upper(), "=" * 30)
    spans = [r for r in bf.fetch(CHROM, P0 - 200, P0 + 200)
             if not (r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate)]
    # group by fragment name to detect overlapping mate pairs
    frag = collections.defaultdict(list)
    for r in spans:
        if r.reference_start <= P0 < r.reference_end:
            frag[r.query_name].append(r)
    alt_reads, ref_reads = [], []
    for r in spans:
        if r.reference_start <= P0 < r.reference_end:
            for (qp, rp) in r.get_aligned_pairs(matches_only=True):
                if rp == P0:
                    b = r.query_sequence[qp]
                    (alt_reads if b == ALT else ref_reads).append((r, qp, r.query_qualities[qp]))
    print(f"fragment groups at site: {len(frag)} distinct query_names spanning site")
    print("FRAGMENT TABLE (query_name -> reads at site, with base/BQ/strand/MDmism):")
    def has_alt(kv):
        for r in kv[1]:
            for (qp, rp) in r.get_aligned_pairs(matches_only=True):
                if rp == P0 and r.query_sequence[qp] == ALT:
                    return 0
        return 1
    for qn, rs in sorted(frag.items(), key=has_alt):
        rows = []
        for r in rs:
            for (qp, rp) in r.get_aligned_pairs(matches_only=True):
                if rp == P0:
                    b = r.query_sequence[qp]
                    bp = r.query_qualities[qp]
                    rows.append((b, int(bp), "F" if not r.is_reverse else "R", r.reference_start,
                                 read_offset(r, P0), (md_positions(r) is not None and (P0 in md_positions(r))),
                                 sorted((p - P0) for p in (md_positions(r) or set()) if abs(p - P0) <= 25),
                                 r.reference_length, r.get_tag('NM') if r.has_tag('NM') else '?'))
        if len(rs) > 1 or rows and rows[0][0] == ALT:
            tag = "  <== ALT" if rows and rows[0][0] == ALT else ""
            print(f"  {qn}: {rows}{tag}")

    # read offset (5p) for ref reads: where does offset 15-18 sit?
    ref_offs = collections.Counter(read_offset(r, P0) for r, q, b in ref_reads)
    alt_offs = collections.Counter(read_offset(r, P0) for r, q, b in alt_reads)
    print(f"ref 5p-offset hist: {sorted(ref_offs.items())}")
    print(f"alt 5p-offset hist: {sorted(alt_offs.items())}")
    # length of alt reads' reference length
    print("alt read ref-lengths:", [(r.reference_length, len(r.query_sequence)) for r, q, b in alt_reads])
    bf.close()

def read_offset(read, rpos):
    return rpos - read.reference_start

if __name__ == "__main__":
    for s in ("tumor", "normal"):
        analyze(s)