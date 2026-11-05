"""Pileup + BQ/strand detail at neighboring sites chr5:30647176, 30647185, 30647172-30647190,
split by read1/read2, and NM>=1 mismatch positions among ref reads."""
import sys
from collections import Counter, defaultdict

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal  # noqa: E402

POS0 = 30647180 - 1


def pileup(f, name, positions):
    f.seek(0) if hasattr(f, "seek") else None
    counts = {}  # 0-based pos -> base -> list of (bq, is_r2, is_reverse)
    for read in f.fetch("chr5", POS0 - 120, POS0 + 120):
        if read.is_duplicate or read.is_secondary or read.is_supplementary or read.is_unmapped:
            continue
        pos = read.get_reference_positions()
        for p in positions:
            if p in pos:
                i = pos.index(p)
                counts.setdefault(p, defaultdict(list))[read.query_sequence[i]].append(
                    (int(read.query_qualities[i]), read.is_read2, read.is_reverse, read.mapping_quality))
    print(f"== {name} ==")
    for p in positions:
        per = counts.get(p, {})
        tot = sum(len(v) for v in per.values())
        row = {b: len(v) for b, v in sorted(per.items())}
        altinfo = ""
        for b in "ACTG":
            if b not in ("C",) and per.get(b):
                v = per[b]
                bqs = [x[0] for x in v]
                r2 = sum(1 for x in v if x[1])
                altinfo += f" | {b}: n={len(v)} bq_med={sorted(bqs)[len(bqs)//2]} bq_min={min(bqs)} r2={r2} mq_med={sorted(x[3] for x in v)[len(v)//2]}"
        print(f"pos {p+1}: depth={tot} {row}{altinfo}")


positions = list(range(30647170 - 1, 30647192))
for name, opener in (("TUMOR", open_tumor), ("NORMAL", open_normal)):
    f = opener()
    pileup(f, name, positions)
    # mismatch positions among NM>=1 ref reads
    mm = Counter()
    for read in f.fetch("chr5", POS0 - 120, POS0 + 120):
        if read.is_duplicate or read.is_secondary or read.is_supplementary or read.is_unmapped:
            continue
        if not read.has_tag("MD"):
            continue
        pos = read.get_reference_positions()
        if POS0 not in pos:
            continue
        i = pos.index(POS0)
        base = read.query_sequence[i]
        if base != "C":  # alt/other reads
            continue
        md = read.get_tag("MD")
        # parse MD
        num, p = "", read.reference_start
        for ch in md:
            if ch.isdigit():
                num += ch
            else:
                p += int(num); num = ""
                if ch == "^":
                    continue
                mm[p + 1] += 1  # 0-based p -> mismatch here; count 1-based
                p += 1
        if num:
            pass
    print(f"{name} mismatch positions among ref(C)-reads (1-based): {dict(sorted(mm.items()))}")
    f.close()