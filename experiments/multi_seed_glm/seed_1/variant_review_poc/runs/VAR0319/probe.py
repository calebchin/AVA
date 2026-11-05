"""VAR0319 custom probe (my modified copy territory; shared script untouched).

Questions the base report left open:
 1. Is "all 5 alt reads within 30bp of an end" specific to alt reads, or does the
    whole pileup sit near read ends there (i.e. coverage pattern artifact)?
 2. Do the alt reads carry other mismatches near the alt base (localized error)?
 3. What do alt-read CIGARs / MQ / mate info look like; is one MQ0 read a repeat-region hit?
 4. Reference-context window around the locus (from the reads themselves, no external file).
"""
import sys, os, statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CH, POS = "chr7", 150016450
POS0 = POS - 1

for name, openf in (("TUMOR", bam_access.open_tumor), ("NORMAL", bam_access.open_normal)):
    bam = openf()
    print(f"===== {name} =====")
    alt_rows, ref_end_dists, all_rows = [], [], []
    for col in bam.pileup(CH, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            a = pr.alignment
            if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
                continue
            qpos = pr.query_position
            if qpos is None:
                continue
            base = a.query_sequence[qpos].upper()
            qlen = a.query_length or len(a.query_sequence)
            end_dist = min(qpos, qlen - 1 - qpos)
            bq = int(a.query_qualities[qpos]) if a.query_qualities else None
            row = dict(base=base, qpos=qpos, qlen=qlen, end_dist=end_dist, bq=bq,
                       mapq=int(a.mapping_quality), rev=a.is_reverse,
                       start=int(a.reference_start), nm=a.get_tag("NM") if a.has_tag("NM") else None,
                       name=a.query_name)
            all_rows.append(row)
            if base == "C":
                alt_rows.append(row)
            elif base == "A":
                ref_end_dists.append(end_dist)
    prim = all_rows
    print("primary depth:", len(prim))
    ed = [r["end_dist"] for r in prim]
    print(f"ALL reads end_dist: n={len(ed)} median={st.median(ed) if ed else None} "
          f"frac<=30={sum(1 for d in ed if d <= 30)/len(ed):.3f} frac<=10={sum(1 for d in ed if d <= 10)/len(ed):.3f}")
    if ref_end_dists:
        print(f"REF reads end_dist: n={len(ref_end_dists)} median={st.median(ref_end_dists)} "
              f"frac<=30={sum(1 for d in ref_end_dists if d <= 30)/len(ref_end_dists):.3f}")
    qlens = [r["qlen"] for r in prim]
    print(f"read lengths: min={min(qlens)} median={st.median(qlens)} max={max(qlens)}")
    starts = [r["start"] for r in prim]
    print(f"distinct fragment starts among primary: {len(set(starts))}/{len(starts)} "
          f"(start span {min(starts)}-{max(starts)})")
    starts_sorted = sorted(set(starts))
    print("start histogram around alt starts:")
    for r in sorted(alt_rows, key=lambda x: x["start"]):
        near = [s for s in starts_sorted if abs(s - r["start"]) <= 12]
        print(f"  ALT start={r['start']} qpos={r['qpos']}/{r['qlen']} end_dist={r['end_dist']} "
              f"bq={r['bq']} mapq={r['mapq']} rev={r['rev']} nm={r['nm']} name={r['name']} "
              f"starts_within_12bp={len(near)}")
    # mismatch density near the alt across alt reads vs matched ref reads at same-ish position:
    # walk each alt read's CIGAR and list all mismatching positions vs ref? We don't have ref fasta;
    # instead use MD tag if present.
    print("alt-read MD tags and full per-read detail:")
    for col in bam.pileup(CH, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            a = pr.alignment
            if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
                continue
            qpos = pr.query_position
            if qpos is None or a.query_sequence[qpos].upper() != "C":
                continue
            md = a.get_tag("MD") if a.has_tag("MD") else None
            print(f"  {a.query_name} MQ={a.mapping_quality} MD={md} cigar={a.cigarstring} "
                  f"start={a.reference_start} matechr={a.next_reference_id} "
                  f"matepos={a.next_reference_start} tlen={a.template_length}")
    # reference context from a mid-read ref read + local mismatch profile for alt reads
    print("local 51bp context around locus (A at center) taken from reads covering POS-25..POS+25:")
    ctx = {}
    for off in range(-25, 26):
        c2 = None
        for col in bam.pileup(CH, POS0 + off, POS0 + off + 1, truncate=True, stepper="nofilter",
                              max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
            p2 = col.reference_pos
            bs = [pr.alignment.query_sequence[pr.query_position].upper()
                  for pr in col.pileups if pr.query_position is not None
                  and not pr.alignment.is_secondary and not pr.alignment.is_duplicate
                  and int(pr.alignment.mapping_quality) >= 30]
            if bs:
                from collections import Counter
                c2 = Counter(bs).most_common(1)[0][0]
        ctx[off] = c2
    s = "".join(ctx[o] if ctx[o] else "?" for o in range(-25, 26))
    print("   ", s[:25], "[A]", s[26:])
    bam.close()