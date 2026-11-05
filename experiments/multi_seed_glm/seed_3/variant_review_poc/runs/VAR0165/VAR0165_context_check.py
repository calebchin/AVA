import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/runs/VAR0165")
from VAR0165_bam_access import open_tumor, open_normal

POS0 = 31087592 - 1  # 0-based
REF, ALT = "A", "C"

for name, fh in (("TUMOR", open_tumor()), ("NORMAL", open_normal())):
    print(f"== {name} ==")
    for r in fh.fetch("chr5", POS0, POS0 + 1):
        if r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_unmapped:
            continue
        if r.query_sequence is None:
            continue
        seq = r.query_sequence
        qual = r.query_qualities
        qpos = r.get_reference_positions(full_length=False)
        idx = None
        for i, p in enumerate(qpos):
            if p == POS0:
                idx = i
                break
        if idx is None:
            continue
        base = seq[idx]
        if base != ALT:
            continue
        bq = qual[idx]
        # context: bases within +/-5 of alt base, with quals
        lo, hi = max(0, idx - 5), min(len(seq), idx + 6)
        ctx = "".join(f"{b}{q:d}" for b, q in zip(seq[lo:hi], qual[lo:hi]))
        # count low-bq bases (<20) within 30bp window around alt base
        wlo, whi = max(0, idx - 30), min(len(seq), idx + 31)
        lowq = sum(1 for q in qual[wlo:whi] if q < 20)
        print(
            f"strand={'+' if not r.is_reverse else '-'} bq={bq} mq={r.mapping_quality} "
            f"idx={idx}/{len(seq)} dist_to_end={min(idx, len(seq)-1-idx)} start={r.reference_start} "
            f"lowq30={lowq} ctx={ctx}"
        )