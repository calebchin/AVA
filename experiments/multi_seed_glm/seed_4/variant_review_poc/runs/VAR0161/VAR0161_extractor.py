import sys, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

POS = 67605862  # 0-based for chr13:67605863 (1-based)
REF, ALT = "C", "T"

for label, fh in (("tumor", open_tumor()), ("normal", open_normal())):
    print(f"=== {label} ===")
    for r in fh.fetch("chr13", POS, POS + 1):
        if r.is_unmapped or r.is_secondary or r.is_supplementary:
            continue
        seq = r.query_sequence
        qual = r.query_qualities
        pos0 = POS
        # translate reference position to read offset
        offset = None
        refpos = r.reference_start
        qpos = 0
        for cigar_op, length in r.cigartuples:
            if cigar_op in (0, 7, 8, 2, 3):  # M/=/X/D/N consume ref
                if refpos <= pos0 < refpos + length:
                    offset = qpos + (pos0 - refpos)
                    break
                refpos += length
                if cigar_op in (0, 7, 8):  # consume query
                    qpos += length
            elif cigar_op in (1, 4):  # I/S consume query only
                qpos += length
        if offset is None or offset >= len(seq):
            continue
        base = seq[offset]
        bq = qual[offset]
        # neighbor mismatch burden within +/-6 bp of the site (M blocks only)
        mism = 0
        tot = 0
        refpos = r.reference_start
        qpos = 0
        for cigar_op, length in r.cigartuples:
            if cigar_op in (0, 7, 8):
                for k in range(length):
                    rp = refpos + k
                    qp = qpos + k
                    if abs(rp - POS) <= 6 and rp < len(r.query_alignment_sequence or "") or abs(rp - POS) <= 6:
                        pass
                # simpler: rebuild below
                refpos += length
                qpos += length
            elif cigar_op in (1, 4):
                qpos += length
            elif cigar_op in (2, 3):
                refpos += length
        tag = r.query_name
        is_alt = base == ALT
        # show 13-mer window context
        win = seq[max(0, offset-6):offset+7]
        wqual = list(qual[max(0, offset-6):offset+7])
        # count mismatches versus reference around site using r.get_aligned_pairs? expensive; use NM tag
        try:
            nm = r.get_tag("NM")
        except KeyError:
            nm = None
        print(f"{tag} strand={'+' if not r.is_reverse else '-'} start={r.reference_start} end={r.reference_end} mapq={r.mapping_quality} dup={r.is_duplicate} base={base} bq={bq} qpos={offset} readlen={len(seq)} NM={nm} window={win} wqual={wqual} prox={r.is_proper_pair}")
