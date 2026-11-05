import sys, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr7", 77064413, "G", "A"
POS0 = POS - 1

for name, fh in (("tumor", open_tumor()), ("normal", open_normal())):
    print(f"== {name} ==")
    for read in fh.fetch(CHROM, POS0, POS):
        if read.is_secondary or read.is_supplementary or read.is_duplicate:
            continue
        seq = read.query_sequence
        qual = read.query_qualities
        pairs = read.get_aligned_pairs(matches_only=False)
        # find query offset at POS
        off = None
        for q, r in pairs:
            if r == POS0 and q is not None:
                off = q
                break
        if off is None:
            continue
        base = seq[off]
        is_alt = (base == ALT)
        # collect all mismatches vs ref (we don't have reference in file; use md tag if present)
        md = None
        if read.has_tag("MD"):
            md = read.get_tag("MD")
        nm = read.get_tag("NM") if read.has_tag("NM") else None
        mismatch_bases = []
        if md:
            # parse MD
            i = 0  # query index
            refpos = read.reference_start
            num = ""
            k = 0
            while k < len(md):
                c = md[k]
                if c.isdigit():
                    num += c
                    k += 1
                    continue
                if num:
                    n = int(num); num = ""
                    i += n; refpos += n
                if c.isalpha():
                    # substitution
                    q_base = seq[i]
                    mismatch_bases.append(f"{c}>{q_base}@{refpos}")
                    i += 1; refpos += 1
                    k += 1
                    continue
                # deletion marker ^
                k += 1
                # consume deleted bases
                while k < len(md) and md[k].isalpha():
                    refpos += 1; k += 1
            if num:
                n = int(num)
        bq = qual[off] if qual is not None else None
        sameGG = sum(1 for b in seq[max(0, off-10):off+10] if False)
        print(f"{read.flag}:{read.mapping_quality}|strand={'R' if read.is_reverse else 'F'}|start={read.reference_start}|b={base}|bq={bq}|NM={nm}|mismatches={mismatch_bases[:12]}")