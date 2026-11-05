import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import pysam
from bam_access import open_tumor, open_normal

POS0 = 10018522  # 0-based

def view(handle, label):
    print("=" * 15, label, "alt-supporting reads", "=" * 15)
    n_tot = n_alt = 0
    fwd = rev = 0
    for r in handle.fetch("chr3", POS0, POS0 + 1):
        if r.is_secondary or r.is_supplementary:
            continue
        qpos = None
        # get query position of the site, accounting for indels
        for qp, rp in r.get_aligned_pairs():
            if rp == POS0:
                qpos = qp
                break
        if qpos is None:
            continue
        if r.is_duplicate:
            continue
        n_tot += 1
        # pysam query_sequence on reverse reads is already alignment-oriented
        # (reverse-complemented, i.e. forward-reference oriented)
        base = r.query_sequence[qpos]
        fbase = base.upper()
        if fbase == "C":
            n_alt += 1
            if r.is_reverse:
                rev += 1
            else:
                fwd += 1
            bq = r.query_qualities[qpos]
            d5 = qpos
            d3 = len(r.query_sequence) - 1 - qpos
            side = "3p" if d3 < d5 else "5p"
            print(f"{label} fbase={fbase} bq={bq} mq={r.mapping_quality} fwdstrand={'+' if not r.is_reverse else '-'} "
                  f"len={len(r.query_sequence)} d5={d5} d3={d3} (variant at {side} end, {min(d5,d3)}bp in) "
                  f"start={r.reference_start} nm={r.get_tag('NM') if r.has_tag('NM') else '?'} "
                  f"endBQ3={list(r.query_qualities[-8:])} endBQ5={list(r.query_qualities[:8])} "
                  f"ctx={r.query_sequence[max(0,qpos-6):qpos+7]}")
    print(f"{label}: total_primary_nondup={n_tot} forwardAlt={fwd} reverseAlt={rev}")

view(open_tumor(), "TUMOR")
view(open_normal(), "NORMAL")