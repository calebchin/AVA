import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr8", 2919712, "C", "T"  # 1-based
POS0 = POS - 1

for label, opener in (("TUMOR", open_tumor), ("NORMAL", open_normal)):
    f = opener()
    print("=" * 25, label)
    for read in f.fetch(CHROM, POS0, POS):
        seq, qual = read.query_sequence, read.query_qualities
        base, bq, refpos = None, None, None
        for qq, rp in read.get_aligned_pairs(matches_only=True):
            if rp == POS0:
                base, bq = seq[qq], int(qual[qq])
                break
        # find all mismatches vs MD tag
        mm = []
        if read.has_tag("MD"):
            import re
            md = read.get_tag("MD")
            idx = read.reference_start
            nums = re.split(r"[ACGTN^]", md)
        # instead: scan for positions where base != ref sequence? We have no ref fasta; use MD tag parse
        mismatches = []
        if read.has_tag("MD"):
            md = read.get_tag("MD")
            i = 0  # query index within aligned block
            rp = read.reference_start
            num = ""
            for ch in md:
                if ch.isdigit():
                    num += ch
                else:
                    rp += int(num) if num else 0
                    num = ""
                    if ch == "^":
                        pass
                    elif ch.isalpha():
                        # substitution at rp, query pos i (approx: aligned block, no indels accounted)
                        mismatches.append((rp + 1, ch))
                    rp += 1 if ch == "^" else 1
                    rp -= 1 if ch == "^" else 0
                    i += 1 if ch != "^" else 0
                if ch.isalpha() and ch != "^":
                    pass
        tag = ""
        if base is not None and (base.upper() == ALT):
            tag = " <<< ALT"
        print(read.query_name, "+" if not read.is_reverse else "-", "start", read.reference_start + 1,
              "mapq", read.mapping_quality, "nm", read.get_tag("NM") if read.has_tag("NM") else None,
              "cig", read.cigarstring, "base", base, "bq", bq, "MD", read.get_tag("MD") if read.has_tag("MD") else None, tag)
    f.close()