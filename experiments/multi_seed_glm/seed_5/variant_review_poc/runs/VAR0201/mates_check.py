"""Check mates of tumor alt reads at chr7:150163311 C>T."""
import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor

POS, REF, ALT = 150163311, "C", "T"
t = open_tumor()
idx = {r.query_name: r for r in t.fetch("chr7", POS - 150, POS + 150) if not r.is_secondary and not r.is_supplementary}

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
    m = idx.get(a.query_name)
    info = "MATE NOT FOUND"
    if m is not None:
        qp = m.get_reference_positions(full_length=True)
        covers = m.reference_start <= POS - 1 < m.reference_end
        base = bq = None
        if covers:
            i = POS - 1 - m.reference_start
            if i < len(qp) and qp[i] is not None:
                base = m.query_sequence[i]
                bq = int(m.query_qualities[i])
        info = f"mate covers={covers} base={base} bq={bq} strand={'-' if m.is_reverse else '+'} read1={m.is_read1} mapq={m.mapping_quality} start={m.reference_start}"
    print(f"  {a.query_name} | alt: read1={a.is_read1} strand={'-' if a.is_reverse else '+'} start={a.reference_start} | {info}")