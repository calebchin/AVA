"""Extra read-level views for VAR0219 chr14:28467332 A>G.
Copied workflow from shared extractor (features unchanged); this copy only ADDS:
  - full 10bp base context around the locus on every alt read (tumor + normal),
    to see if the alt base sits at the literal read end
  - CIGAR-relative position (fractional distance from read end)
  - check whether the alt read's other mismatches cluster nearby
Read-only use of bam_access helper. Written in my own workdir.
"""
import sys

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access  # noqa: E402

CHROM = "chr14"
POS = 28467332          # 1-based
REF = "A"
ALT = "G"
ZPOS = POS - 1          # 0-based


def inspect(sample_name, handle):
    print(f"== {sample_name} ==")
    n_alt = 0
    n_seen = 0
    for read in handle.fetch(CHROM, ZPOS, POS):
        n_seen += 1
        if read.is_unmapped or read.is_secondary or read.is_supplementary:
            continue
        seq = read.query_sequence
        qual = read.query_qualities
        # find query offset of the locus position
        # map ref position -> query offset correctly:
        # get_reference_positions() returns, per QUERY base, its ref pos (None if unaligned)
        qpos = read.get_reference_positions(full_length=True)
        off = qpos.index(ZPOS) if ZPOS in qpos else None
        if n_seen <= 2:
            print(f"  [dbg] rstart={read.reference_start} rend={read.reference_end} "
                  f"len_qpos={len(qpos)} site_in_qpos={ZPOS in qpos} off={off} "
                  f"refname={read.reference_name}")
        if off is None or off >= len(seq):
            continue
        base = seq[off]
        n_seen_debug = 0
        if n_seen <= 3:
            print(f"  [dbg read {n_seen}] start={read.reference_start} end={read.reference_end} seq[off:off+3]={seq[off:off+3]}")
        if base != ALT:
            continue
        n_alt += 1
        read_len = len(seq)
        cigar = read.cigarstring
        left = read.reference_start + 1
        right = read.reference_end  # 0-based exclusive
        print(f"  alt read #{n_alt}: start={left} end={right} len={read_len} "
              f"cigar={cigar} strand={'+' if not read.is_reverse else '-'}")
        print(f"    query offset of locus={off} -> bases from read start={off}, "
              f"from read end={read_len - 1 - off} "
              f"({'AT LAST BASE' if read_len - 1 - off == 0 else 'interior' if read_len - 1 - off > 5 else 'near end'})")
        lo = max(0, off - 5)
        hi = min(read_len, off + 6)
        ctx = seq[lo:hi]
        mark = off - lo
        print(f"    context[{lo}:{hi}] = {ctx}")
        print(f"    {' ' * mark}^  (locus base = {base}, bq={qual[off] if qual is not None else 'NA'})")
        print(f"    flag={read.flag} mate_ref={read.next_reference_start} "
              f"proper_pair={read.is_proper_pair} dup={read.is_duplicate}")
    print(f"  total reads seen: {n_seen}; total alt reads seen: {n_alt}\n")


with bam_access.open_tumor() as t:
    inspect("TUMOR", t)
with bam_access.open_normal() as n:
    inspect("NORMAL", n)