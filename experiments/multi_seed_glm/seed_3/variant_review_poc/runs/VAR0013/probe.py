"""VAR0013 custom probe: read-level detail at chr19:11556735 T>C"""
import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

POS = 11556735
IDX = POS - 1
CHROM = "chr19"

for label, fh in (("TUMOR", open_tumor()), ("NORMAL", open_normal())):
    print(f"===== {label} =====")
    for r in fh.fetch(CHROM, IDX, IDX + 1):
        if r.is_secondary or r.is_supplementary:
            continue
        vpos = None
        for qpos, refpos in r.get_aligned_pairs():
            if refpos == IDX:
                vpos = qpos
                break
        if vpos is None:
            continue
        seq = r.query_sequence
        qual = r.query_qualities
        base = seq[vpos]
        bq = qual[vpos]
        s = r.reference_start
        # mismatches within +/-25 bp using MD tag
        md = r.get_tag("MD") if r.has_tag("MD") else None
        mmlist = []
        if md:
            refp = s
            n = ""
            i = 0
            while i < len(md):
                c = md[i]
                if c.isdigit():
                    n += c
                    i += 1
                    continue
                if n:
                    refp += int(n)
                    n = ""
                if c == "^":
                    i += 1
                    dele = ""
                    while i < len(md) and md[i].isalpha():
                        dele += md[i]
                        i += 1
                    refp += len(dele)
                    continue
                if c.isalpha():
                    # substitution(s), possibly like "AT" consecutive no
                    if abs(refp - IDX) <= 25:
                        mmlist.append(f"{refp}{c}")
                    refp += 1
                    i += 1
            if n:
                refp += int(n)
        r1 = "/1" if r.is_read1 else ("/2" if r.is_read2 else "")
        print(f"{r.query_name}{r1} strand={'+' if not r.is_reverse else '-'} start={s} end={r.reference_end} mapq={r.mapping_quality} bq={bq} base={base} nm={r.get_tag('NM') if r.has_tag('NM') else '?'} mm_near={mmlist} dup={r.is_duplicate}")
    fh.close()