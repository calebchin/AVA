"""Fetch true mates (by next_reference_start) of tumor alt reads at chr7:150163311 C>T."""
import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor

POS, REF, ALT = 150163311, "C", "T"
t = open_tumor()
alts = []
for r in t.fetch("chr7", POS - 1, POS):
    if r.is_secondary or r.is_supplementary or r.is_unmapped:
        continue
    qp = r.get_reference_positions(full_length=True)
    i = POS - 1 - r.reference_start
    if r.reference_start <= POS - 1 < r.reference_end and i < len(qp) and qp[i] is not None and r.query_sequence[i] == ALT:
        alts.append(r)

print(f"alt reads: {len(alts)}")
for a in alts:
    ms = a.next_reference_start
    me = a.next_reference_start + (a.infer_query_length() or 150)
    mate = None
    for m in t.fetch("chr7", ms, ms + 1):
        if m.query_name == a.query_name and m.is_supplementary is False:
            if (m.is_read1, m.is_read2) != (a.is_read1, a.is_read2):
                mate = m
    if mate is None:
        print(f"  {a.query_name} altstrd={'-' if a.is_reverse else '+'} | MATE NOT FETCHED (mate_start={ms})")
        continue
    qp = mate.get_reference_positions(full_length=True)
    covers = mate.reference_start <= POS - 1 < mate.reference_end
    base = bq = None
    if covers:
        i = POS - 1 - mate.reference_start
        if i < len(qp) and qp[i] is not None:
            base = mate.query_sequence[i]
            bq = int(mate.query_qualities[i])
    print(f"  {a.query_name} alt read1={a.is_read1} strd={'-' if a.is_reverse else '+'} | mate read1={mate.is_read1} strd={'-' if mate.is_reverse else '+'} start={mate.reference_start} mapq={mate.mapping_quality} covers_locus={covers} base={base} bq={bq} nm={mate.get_tag('NM') if mate.has_tag('NM') else '?'}")