import sys
scriptdir = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts"
sys.path.insert(0, scriptdir)
from bam_access import open_tumor, open_normal

chrom, pos = "chr2", 169936373  # 1-based
fh = open_tumor()


def parse_md(md):
    # returns list of (read_offset, ref_base)
    out, i = [], 0
    num = ""
    for c in md:
        if c.isdigit():
            num += c
        else:
            skip = int(num) if num else 0
            i += skip
            out.append((i, c))
            i += 1
            num = ""
    if num:  # trailing matches
        i += int(num)
    return out, i


for read in fh.fetch(chrom, pos - 1, pos):
    if read.is_unmapped or read.is_secondary or read.is_supplementary:
        continue
    pairs = read.get_aligned_pairs()
    qoff = next((q for q, r in pairs if r == pos - 1), None)
    if qoff is None:
        continue
    base = read.query_sequence[qoff]
    if base != "G":
        continue
    md = read.get_tag("MD")
    mm, alen = parse_md(md)
    print(f"read start={read.reference_start + 1} strand={'-' if read.is_reverse else '+'} "
          f"varBQ={read.query_qualities[qoff]} md={md} alen~{alen}")
    seq = read.query_sequence
    qual = read.query_qualities
    for off, refb in mm:
        if off == qoff:
            print(f"   offset {off}: variant, read={seq[off]} ref={refb} bq={qual[off]}")
        else:
            # genomic position of that mismatch
            gpos = None
            for q, r in pairs:
                if q == off:
                    gpos = r
                    break
            print(f"   offset {off}: read={seq[off]} ref={refb} bq={qual[off]} "
                  f"gpos={gpos + 1 if gpos is not None else '?'} "
                  f"(+{off - qoff} from variant)")

# reference context: pull ref-foward read bases around the locus from a ref read
rpos = {r: q for q, r in read.get_aligned_pairs() if q is not None} if False else None
ctx_start = pos - 1 - 20
ctx_read = next((rd for rd in fh.fetch(chrom, pos - 1, pos)
                 if not rd.is_unmapped and not rd.is_secondary and not rd.is_supplementary
                 and rd.reference_start <= ctx_start and rd.reference_end >= pos + 90
                 and not rd.is_reverse), None)
if ctx_read:
    idx = next((q for q, r in ctx_read.get_aligned_pairs() if r == ctx_start), None)
    print("\nnearby +/- context from a ref-forward read:",
          ctx_read.query_sequence[idx - 20: idx + 90] if idx is not None else "n/a")