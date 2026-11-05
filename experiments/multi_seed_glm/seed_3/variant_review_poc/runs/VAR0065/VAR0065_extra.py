import sys, json, statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
import bam_access

POS = 12700623  # 1-based
REF, ALT = "G", "T"
pos0 = POS - 1

bt = bam_access.open_tumor()
bn = bam_access.open_normal()

def summarize(bam, label):
    pileup = list(bam.pileup(contig="chr1", start=pos0, stop=POS)) if False else None
    reads = bam.fetch(contig="chr1", start=pos0, stop=POS)
    ref_nm, ref_bq, alts = [], [], []
    for r in reads:
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        seq = r.query_sequence
        qual = r.query_qualities
        nm = r.get_tag("NM") if r.has_tag("NM") else None
        pos = r.query_alignment_start
        try:
            pairs = r.get_aligned_pairs(matches_only=False)
        except Exception:
            pairs = []
        base_at = None
        for qpos, rpos in pairs:
            if rpos == pos0 and qpos is not None:
                base_at = (seq[qpos], int(qual[qpos]), qpos)
        if base_at is None:
            continue
        if nm is not None:
            ref_nm.append(nm)
        if base_at[0] == ALT:
            # positions of all mismatches vs reference on this read
            mism_qpos = []
            for qpos, rpos in pairs:
                if rpos is None or qpos is None:
                    continue
                rb = bam.get_reference_sequence("chr1") if False else None
                mism_qpos.append((rpos, qpos))
            alts.append({
                "qname": r.query_name, "strand": "+" if not r.is_reverse else "-",
                "base": base_at[0], "bq": base_at[1], "mapq": r.mapping_quality,
                "nm": nm, "start1": r.reference_start + 1, "rlen": r.query_length,
                "end_dist": min(base_at[2], r.query_length - 1 - base_at[2]),
                "cigar": r.cigarstring,
            })
    print(label, "n_with_base=", len(alts), "ref_nm_med=", st.median(ref_nm) if ref_nm else None,
          "ref_nm=", sorted(ref_nm))
    for a in alts:
        print(a)

summarize(bt, "TUMOR")
summarize(bn, "NORMAL")

# context: neighbor reference bases around chr1:12700623 to look for context-driven error
# (homopolymer / low-complexity neighborhood)
try:
    fa = bt
    import pysam
    region = bt.fetch(contig="chr1", start=pos0 - 4, stop=POS + 4)
    seqs = set()
    for r in region:
        if r.seq:
            seqs.add(r.seq)
    for s in list(seqs)[:1]:
        print("read seqs around:", s)
except Exception as e:
    print("ctx err", e)