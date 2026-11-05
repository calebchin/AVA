import sys, statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
import pysam

chrom, pos1, ref, alt = "chr9", 85626698, "G", "C"
pos0 = pos1 - 1

def survey(bam, label):
    ref_nm, alt_nm, alt_offsets, alt_cycle, dup_flags, alt_first_sec = [], [], [], [], 0, []
    other_bases = {}
    fwd_alt, rev_alt, fwd_ref, rev_ref = 0, 0, 0, 0
    for pr in bam.pileup(chrom, pos0, pos1+1, truncate=True, stepper="nofilter", min_base_quality=0):
        if pr.reference_pos != pos0: continue
        for aln in pr.pileups:
            a = pr.alignment if False else aln.alignment
            if a.is_duplicate: dup_flags += 1
            if a.is_secondary or a.is_supplementary or a.is_unmapped or a.is_qcfail: continue
            if aln.is_refskip: continue
            if aln.is_del: continue
            q = aln.alignment.query_sequence[aln.query_position]
            read_pos = aln.query_position
            rlen_aln = a.query_alignment_end - a.query_alignment_start
            base = q.upper()
            nm = a.get_tag("NM") if a.has_tag("NM") else None
            if base == alt:
                alt_nm.append(nm); alt_offsets.append(read_pos/rlen_aln); alt_cycle.append(read_pos)
                if a.is_reverse: rev_alt += 1
                else: fwd_alt += 1
                if a.is_read2: alt_first_sec.append("r2")
                else: alt_first_sec.append("r1")
            elif base == ref:
                ref_nm.append(nm)
                if a.is_reverse: rev_ref += 1
                else: fwd_ref += 1
            else:
                other_bases[base] = other_bases.get(base, 0) + 1
    print(label, "ref_n=%d refNM_m=%.2f/%s" % (len(ref_nm), st.mean([x for x in ref_nm if x is not None]) if ref_nm and any(x is not None for x in ref_nm) else -1, st.median([x for x in ref_nm if x is not None]) if ref_nm and any(x is not None for x in ref_nm) else None))
    if alt_nm:
        print(label, "alt_n=%d altNM_m=%.2f med=%s alt_relpos med=%.2f min=%.2f max=%.2f" % (
            len(alt_nm), st.mean([x for x in alt_nm if x is not None]), st.median([x for x in alt_nm if x is not None]),
            st.median(alt_offsets), min(alt_offsets), max(alt_offsets)))
        print(label, "read1/read2:", alt_first_sec.count("r1"), "/", alt_first_sec.count("r2"))
    print(label, "strands ref f/r=%d/%d alt f/r=%d/%d other=%s dupflag=%d" % (fwd_ref, rev_ref, fwd_alt, rev_alt, other_bases, dup_flags))

survey(open_tumor(), "TUMOR")
survey(open_normal(), "NORMAL")
