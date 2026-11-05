import sys, statistics
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr21", 36348253, "A", "G"
p0 = POS - 1  # 0-based

def scan(handle, label):
    nm_ref, nm_alt, ctx_alt = [], [], []
    for read in handle.fetch(CHROM, p0 - 60, p0 + 60):
        if read.is_unmapped or read.is_secondary or read.is_supplementary:
            continue
        # find query base at POS
        qpos = read.cigar.get_query_position(0) if False else None
        # manual: walk cigar
        ref_i = read.reference_start
        q_i = 0
        qbase = None
        for (op, ln) in read.cigar:
            if op in (0, 7, 8):  # M,X,=
                if ref_i <= p0 < ref_i + ln:
                    qbase = read.query_sequence[q_i + (p0 - ref_i)]
                    break
                ref_i += ln; q_i += ln
            elif op in (1, 4):
                q_i += ln
            elif op in (2, 3):
                ref_i += ln
            elif op == 6:
                ref_i += ln; q_i += ln
            else:
                return
        if qbase is None:
            continue
        nm = read.get_tag("NM") if read.has_tag("NM") else None
        if qbase == ALT:
            nm_alt.append(nm)
            # bases at POS-1..POS+1 (query coords) for context
            ctx_alt.append((read.query_name[:6], read.is_reverse, read.query_sequence[max(0,q_i-1):q_i+1] if False else None))
        elif qbase == REF and read.reference_length and (read.reference_start <= p0 < read.reference_start + read.reference_length):
            nm_ref.append(nm)
    print(label, "n_ref", len(nm_ref), "ref_NM_med", statistics.median(nm_ref) if nm_ref else None,
          "ref_NM_mean", round(sum(nm_ref)/len(nm_ref),2) if nm_ref else None, "ref_NM_max", max(nm_ref) if nm_ref else None,
          "alt_NM", nm_alt)

t = open_tumor(); scan(t, "TUMOR")
n = open_normal(); scan(n, "NORMAL")
