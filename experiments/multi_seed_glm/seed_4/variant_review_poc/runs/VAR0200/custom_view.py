"""Custom deeper read-level view for VAR0200 chr1:159049177 T>C."""
import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import pysam
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr1", 159049177, "T", "C"
P0 = POS - 1  # 0-based
W = 80

def window_reads(bam, label):
    print(f"===== {label} =====")
    for r in bam.fetch(CHROM, P0 - W, P0 + W):
        if not r.is_unmapped and r.reference_start <= P0 < r.reference_end:
            seq = r.query_sequence
            qual = r.query_qualities
            # offset of POS in query
            off = P0 - r.reference_start
            base = seq[off] if 0 <= off < len(seq) else "?"
            q = qual[off] if 0 <= off < len(qual) else -1
            print(f"name={r.query_name} flag={r.flag} start={r.reference_start+1} end={r.reference_end} "
                  f"len={r.query_length} strand={'+' if not r.is_reverse else '-'} mapq={r.mapping_quality} "
                  f"base={base} bq={q} nm={r.get_tag('NM') if r.has_tag('NM') else None} "
                  f"mateStart={(r.next_reference_start if r.next_reference_start>0 else -1)} mateChr={r.next_reference_id} "
                  f"dup={r.is_duplicate} supp={r.is_supplementary} sec={r.is_secondary} "
                  f"insert={r.template_length} cigar={r.cigarstring if r.cigarstring else ''}")
    print()

window_reads(open_tumor(), "TUMOR (reads spanning locus, +/-80bp)")
window_reads(open_normal(), "NORMAL")

# detailed mismatch context for alt-supporting tumor reads
print("===== TUMOR alt-read detail (MD/NM mismatch map, cycle position) =====")
tf = open_tumor()
for r in tf.fetch(CHROM, P0 - W, P0 + W):
    if r.is_unmapped or not (r.reference_start <= P0 < r.reference_end):
        continue
    off = P0 - r.reference_start
    if off >= len(r.query_sequence) or r.query_sequence[off] != ALT:
        continue
    print(f"{r.query_name} start={r.reference_start+1} end={r.reference_end} strand={'+' if not r.is_reverse else '-'} "
          f"mapq={r.mapping_quality} bq={r.query_qualities[off]} readlen={r.query_length} "
          f"posInRead(off5/3)={off}/{len(r.query_sequence)-off}")
    print(f"  cigar={r.cigarstring}")
    if r.has_tag("MD"):
        print(f"  MD={r.get_tag('MD')}")
    if r.has_tag("NM"):
        print(f"  NM={r.get_tag('NM')}")
    # list other mismatches (non-M, or mismatched bases) along read with positions
    aln = r.get_aligned_pairs(matches_only=False)
    seq, qual, refstart = r.query_sequence, r.query_qualities, r.reference_start
    mism = []
    for qp, rp in aln:
        if rp is None or qp is None:
            mism.append(f"indel@ref{rp if rp is not None else 'NA'}")
            continue
        if rp == P0:
            continue
        rbase = None
        try:
            rbase = r.get_reference_sequence() if False else None
        except Exception:
            pass
        mism.append(f"q{qp+1}:r{rp+1}:{seq[qp]}")
    # we cannot know ref bases w/o MD; just print MD
    n_alt_in_read = sum(1 for qp, rp in aln if qp is not None and rp is not None and rp == P0)
    lo, hi = max(0, off-15), min(len(seq), off+16)
    print(f"  context: {seq[lo:off].lower()}[{seq[off]}q{qual[off]}]{seq[off+1:hi].lower()}")
    print()