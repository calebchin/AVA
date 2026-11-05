"""Resolve VAR0152 read geometry: alt read CIGARs, local bases around the variant,
and MD-declared mismatch positions vs actual reference."""
import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor
import re

POS0 = 17903637  # 0-based variant position (1-based 17903638)

def md_positions(aln):
    md = dict(aln.get_tags()).get("MD")
    if md is None:
        return []
    out = []
    idx = 0
    for num, op in re.findall(r"(\d+)|([ACGTN])", md):
        if num:
            idx += int(num)
        else:
            out.append((aln.reference_start + idx, op))
            idx += 1
    return out  # 0-based ref pos + ref base mismatched

def main():
    f = open_tumor()
    for pread in f.pileup("chr17", POS0, POS0 + 1, truncate=True, stepper="nofilter", min_base_quality=0):
        if pread.reference_pos != POS0:
            continue
        for r in pread.pileups:
            a = r.alignment
            if a.is_secondary or a.is_supplementary or a.is_unmapped or r.is_del or r.is_refskip:
                continue
            qp = r.query_position
            if qp is None:
                continue
            base = a.query_sequence[qp]
            if base != "G":
                continue
            tags = dict(a.get_tags())
            print("READ", a.query_name, "start0", a.reference_start,
                  "end0", a.reference_end, "cigar", a.cigarstring,
                  "rev", a.is_reverse, "mq", a.mapping_quality,
                  "bq@var", a.query_qualities[qp],
                  "NM", tags.get("NM"), "MD", tags.get("MD"),
                  "AS", tags.get("AS"), "XS", tags.get("XS"))
            print("   md_mismatches(0-based ref pos,refbase):", md_positions(a))

    # reference-orientation sanity: count bases on ALL reads at 1-based 17903630..17903641
    for one_based in (17903630, 17903631, 17903632, 17903633, 17903638, 17903639, 17903649, 17903647):
        p0 = one_based - 1
        counts = {}
        for pread in f.pileup("chr17", p0, p0 + 1, truncate=True, stepper="nofilter", min_base_quality=0):
            if pread.reference_pos != p0:
                continue
            for r in pread.pileups:
                if r.alignment.is_secondary or r.alignment.is_supplementary or r.is_del or r.is_refskip:
                    continue
                qp = r.query_position
                if qp is None:
                    continue
                b = r.alignment.query_sequence[qp]
                counts[b] = counts.get(b, 0) + 1
        print("pos1based", one_based, counts)

main()