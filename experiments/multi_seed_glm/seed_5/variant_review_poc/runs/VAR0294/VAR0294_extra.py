"""Custom context checks for VAR0294 chr22:24192915 G>T (read-level only)."""
import sys, statistics as st
from collections import Counter

SCRIPTS = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts"
sys.path.insert(0, SCRIPTS)
import bam_access  # noqa: E402

CHROM, POS0 = "chr22", 24192915 - 1
POS1 = POS0 + 1


def nm_val(a):
    try:
        return int(a.get_tag("NM"))
    except (KeyError, ValueError):
        return None


def mismatch_map(a, ref_seq_holder):
    """Positions (query offset) where read differs from ref, from MD if present, else skip."""
    try:
        md = a.get_tag("MD")
    except KeyError:
        return None, None
    return md, a.cigartuples


def collect(bam, label):
    rows = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            a = pr.alignment
            if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
                continue
            qpos = pr.query_position
            if qpos is None or a.query_sequence is None:
                continue
            end_dist = min(qpos, (a.query_length or len(a.query_sequence)) - 1 - qpos)
            md, _ = mismatch_map(a, None)
            rows.append(dict(base=a.query_sequence[qpos].upper(), mapq=a.mapping_quality,
                             strand="-" if a.is_reverse else "+", nm=nm_val(a),
                             md=md, start=int(a.reference_start), end_dist=end_dist,
                             name=a.query_name))
    print(f"== {label}: {len(rows)} primary reads at {CHROM}:{POS1}")
    nms = [r["nm"] for r in rows if r["nm"] is not None]
    print(f"  NM(n={len(nms)}) median={st.median(nms) if nms else None} mean="
          f"{round(st.mean(nms),2) if nms else None} dist={Counter(nms)}")
    return rows


print("### TUMOR ###")
tr = collect(bam_access.open_tumor(), "tumor")
alt = [r for r in tr if r["base"] == "T"]
ref = [r for r in tr if r["base"] == "G"]
oth = [r for r in tr if r["base"] not in ("G", "T")]
print(f"  alt(N={len(alt)}) starts={Counter(r['start'] for r in alt)}")
print(f"  ref NM median={st.median([r['nm'] for r in ref if r['nm'] is not None])} "
      f"mean={round(st.mean([r['nm'] for r in ref if r['nm'] is not None]),2)}")
print("  alt read MD strings / names / strand / mapq / end_dist / NM:")
for r in alt:
    print(f"    {r['name']} {r['strand']} MAPQ={r['mapq']} end_dist={r['end_dist']} NM={r['nm']} MD={r['md']}")
print("  ref read MD strings (first 12):")
names = set()
for r in ref[:12]:
    print(f"    {r['name']} {r['strand']} MAPQ={r['mapq']} end_dist={r['end_dist']} NM={r['nm']} MD={r['md']}")
    names.add(r["name"])
print("  other bases:", Counter(r["base"] for r in oth))

print()
print("### NORMAL ###")
nr = collect(bam_access.open_normal(), "normal")
print("  alt reads in normal:", [r for r in nr if r["base"] == "T"])
print("  normal base counts:", Counter(r["base"] for r in nr))
print("  normal start positions near tumor alt starts:", Counter(r["start"] for r in nr))