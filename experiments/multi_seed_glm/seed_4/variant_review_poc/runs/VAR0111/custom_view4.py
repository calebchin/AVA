"""Round 4: fragment structure of alt vs ref reads at same starts; ref context."""
import sys, collections, re
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
import pysam
pysam.set_verbosity(0)

CHROM, POS = "chr1", 28190250
P0 = POS - 1

def base_at_site(read):
    for (qp, rp) in read.get_aligned_pairs(matches_only=True):
        if rp == P0:
            return read.query_sequence[qp]
    return None

def analyze(sample):
    bf = open_tumor() if sample == "tumor" else open_normal()
    reads = list(bf.fetch(CHROM, P0 - 200, P0 + 200))
    byname = collections.defaultdict(list)
    for r in reads:
        if r.is_secondary or r.is_supplementary: continue
        byname[r.query_name].append(r)
    print("=" * 25, sample, "=" * 25)
    print("-- alt fragments full structure --")
    for qn, rs in byname.items():
        if any(base_at_site(r) == "A" for r in rs if r.reference_start <= P0 < r.reference_end):
            for r in rs:
                print(f"   {'R1' if r.is_read1 else 'R2'} {qn}: {'F' if not r.is_reverse else 'R'} "
                      f"start={r.reference_start} refL={r.reference_length} TLEN={r.template_length} "
                      f"mateStart={r.next_reference_start} spans={(r.reference_start <= P0 < r.reference_end)} "
                      f"base={base_at_site(r) if r.reference_start <= P0 < r.reference_end else '-'} "
                      f"prop={r.is_proper_pair} len_seq={len(r.query_sequence)} "
                      f"5clip={r.query_alignment_start} clip3={len(r.query_sequence)-r.query_alignment_end}")
    # ref reads starting 28190231-28190234
    print("-- ref reads starting 0-based 28190231..28190234 --")
    for qn, rs in byname.items():
        for r in rs:
            if r.reference_start in (28190231, 28190232, 28190233, 28190234) and \
               r.reference_start <= P0 < r.reference_end and base_at_site(r) == "G":
                print(f"   {qn}: {'F' if not r.is_reverse else 'R'} start={r.reference_start} "
                      f"refL={r.reference_length} TLEN={r.template_length} len_seq={len(r.query_sequence)} "
                      f"off5p={P0-r.reference_start} NM={r.get_tag('NM') if r.has_tag('NM') else '?'}")
    # reference context: from a long NM=0 G read
    for qn, rs in byname.items():
        for r in rs:
            if (r.reference_start <= P0 - 15 and P0 + 15 < r.reference_end) and \
               (not r.has_tag("NM") or r.get_tag("NM") == 0) and base_at_site(r) == "G" and not r.is_reverse:
                seq = r.query_sequence
                qoff = P0 - r.reference_start
                print(f"   ref context from {qn}: {seq[qoff-12:qoff]} [{seq[qoff]}] {seq[qoff+1:qoff+13]}")
if __name__ == "__main__":
    import pysam as _p
    analyze("tumor")
    analyze("normal")