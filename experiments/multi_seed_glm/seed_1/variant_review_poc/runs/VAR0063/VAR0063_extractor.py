"""Custom check for VAR0063 chr11:1873867 A>G:
inspect qnames/mate relationships of alt reads in tumor and normal
to see whether alt support comes from one fragment (mate-pair stack)."""
import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

POS0 = 1873867 - 1  # 0-based
for name, fh in (("tumor", open_tumor()), ("normal", open_normal())):
    print(f"== {name} ==")
    for r in fh.fetch("chr11", POS0 - 60, POS0 + 60):
        if r.is_secondary or r.is_supplementary:
            continue
        seq = r.query_sequence
        qual = r.query_qualities
        if seq is None:
            continue
        # translate ref pos to query index (no indels assumed at this base; check CIGAR ops)
        qi = None
        refp = r.reference_start
        for op, ln in r.cigartuples or []:
            if op in (0, 7, 8):
                if refp <= POS0 < refp + ln:
                    qi = (POS0 - refp) + sum(0 for _ in ())
                    break
                refp += ln
            elif op in (2, 3, 6):
                refp += ln
            elif op == 4:
                # soft clip: query consumed but not ref; base before ref start handling
                if refp == POS0:
                    continue
            elif op in (1,):
                pass
        if qi is None:
            continue
        base = seq[qi]
        q = qual[qi] if qual is not None else None
        tag = "ALT" if base == "G" else "."
        dist_to_end = min(qi, len(seq) - 1 - qi)
        mate = ""
        if r.next_reference_start is not None and r.reference_name == r.next_reference_name:
            mate = f" mate_pos={r.next_reference_start+1}"
        print(f"{tag} {r.query_name} strand={'+' if not r.is_reverse else '-'} base={base} bq={q} "
              f"mapq={r.mapping_quality} qi={qi} readlen={len(seq)} enddist={dist_to_end} "
              f"start={r.reference_start+1}{mate} dup={r.is_duplicate} nm={r.get_tag('NM') if r.has_tag('NM') else '?'}")
    fh.close()