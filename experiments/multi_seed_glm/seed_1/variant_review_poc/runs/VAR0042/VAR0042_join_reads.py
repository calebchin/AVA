#!/usr/bin/env python
"""Join per-read bases at chr8:134551400 and chr8:134551401 (tumor + normal):
is the A at 400 and the A at 401 on the SAME reads? MD reference letters?"""
import json, sys
from collections import Counter
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM = "chr8"
P400, P401 = 134551400, 134551401


def md_map(aln):
    try:
        md = aln.get_tag("MD")
    except KeyError:
        return {}
    out, refpos, num, i = {}, aln.reference_start, "", 0
    while i < len(md):
        c = md[i]
        if c.isdigit():
            num += c; i += 1; continue
        refpos += int(num) if num else 0; num = ""
        if c in "ACGTN":
            out[refpos + 1] = c; refpos += 1; i += 1
        else:
            j = i + 1
            while j < len(md) and md[j] not in "ACGTN":
                j += 1
            refpos += j - i; i = j
    return out


def collect(bam, name):
    per_read = {}
    for col in bam.pileup(CHROM, P400 - 1, P401, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        p1 = col.reference_pos + 1
        if p1 not in (P400, P401):
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qpos = pr.query_position
            if qpos is None:
                continue
            k = aln.query_name
            per_read.setdefault(k, {})[p1] = dict(
                base=aln.query_sequence[qpos].upper(),
                bq=int(aln.query_qualities[qpos]) if aln.query_qualities is not None else None,
                rev=aln.is_reverse,
                md400=md_map(aln).get(P400), md401=md_map(aln).get(P401),
                nm=(int(aln.get_tag("NM")) if aln.has_tag("NM") else None))
    combos = Counter()
    for k, v in per_read.items():
        b400 = v.get(P400, {}).get("base", "-")
        b401 = v.get(P401, {}).get("base", "-")
        m400 = v.get(P400, {}).get("md400") if v.get(P400) else None
        combos[(b400, b401, m400)] += 1
    # alt@401 reads: bq at 400, strand, nm
    detail = []
    for k, v in per_read.items():
        if v.get(P401, {}).get("base") == "A":
            d400 = v.get(P400)
            detail.append(dict(b400=d400["base"] if d400 else "-", bq400=d400["bq"] if d400 else None,
                               md400=d400["md400"] if d400 else None, rev=v[P401]["rev"],
                               nm=v[P401]["nm"], bq401=v[P401]["bq"]))
    print("==", name)
    print(" read-level combos (base400, base401, mdRefLetter@400):")
    for c, n in combos.most_common():
        print("   ", c, n)
    bq400_alt = [d["bq400"] for d in detail if d["bq400"] is not None]
    print(" alt@401 reads:", len(detail),
          "| all have base400==A:", all(d["b400"] == "A" for d in detail),
          "| med bq@400:", sorted(bq400_alt)[len(bq400_alt) // 2] if bq400_alt else None,
          "| mdref@400 among alt:", Counter(d["md400"] for d in detail),
          "| strand:", Counter(d["rev"] for d in detail),
          "| nm:", Counter(d["nm"] for d in detail))
    # reads with A@400 but not A@401
    odd = [k for k, v in per_read.items() if v.get(P400, {}).get("base") == "A" and v.get(P401, {}).get("base") != "A"]
    print(" reads with A@400 but ref@401:", len(odd))
    return per_read


with bam_access.open_tumor() as tb:
    collect(tb, "tumor")
with bam_access.open_normal() as nb:
    collect(nb, "normal")