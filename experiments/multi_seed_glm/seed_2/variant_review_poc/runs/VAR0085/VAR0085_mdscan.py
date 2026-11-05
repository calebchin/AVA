#!/usr/bin/env python
"""VAR0085 supplementary view v3: MD-derived mismatch positions for REF reads
(TUMOR + NORMAL) at the locus, and pileup of neighbors 39329721/39329720/39329719."""
import sys, json, collections, statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CHROM, POS1, POS0, REF, ALT = "chr10", 39329718, 39329717, "A", "T"


def parse_offsets(md):
    out, i, num, j = [], 0, "", 0
    while j < len(md):
        ch = md[j]
        if ch.isdigit():
            num += ch
        elif ch == "^":
            i += int(num or "0"); num = ""
            j += 1
            while j < len(md) and md[j].isalpha():
                j += 1
        else:
            i += int(num or "0"); num = ""
            if ch in "ACGTN":
                out.append(i)
            i += 1
        j += 1
    return out


def scan(bam, tag):
    pos_hist = collections.Counter()
    reads_hist = collections.Counter()
    nb = {}
    nbases = collections.Counter()
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1000000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            try:
                md = str(aln.get_tag("MD"))
            except KeyError:
                md = None
            base = aln.query_sequence[qpos].upper()
            (nb if base == REF else reads_hist)[base] = (nb if base == REF else reads_hist).get(base, 0) + 1
            if md:
                for off in parse_offsets(md):
                    pos_hist[tag + ":" + str(1 + int(aln.reference_start) + off)] += 1
            if md:
                pass
            for p in [39329716, 39329719, 39329720, 39329721, 39329722]:
                pass
    return pos_hist, dict(sorted(reads_hist.items()))


for tag, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    # neighborhood pileup: what bases appear at 39329719-39329722 across all reads
    nb_counts = {p: collections.Counter() for p in range(39329715, 39329726)}
    for col in bam.pileup(CHROM, 39329714, 39329725, truncate=True, stepper="nofilter",
                          max_depth=1000000, min_base_quality=0, ignore_overlaps=False):
        p1 = col.reference_pos + 1
        if p1 in nb_counts:
            for pr in col.pileups:
                aln = pr.alignment
                if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                    continue
                qp = pr.query_position
                if qp is None or aln.query_sequence is None:
                    continue
                bq = int(aln.query_qualities[qp]) if aln.query_qualities else None
                nb_counts[p1][(aln.query_sequence[qp].upper(), bq)] += 1
    ph, base_hist = scan(bam, tag)
    top = ph.most_common(12)
    print(f"== {tag} center-base histogram: {base_hist}")
    print(f"== {tag} MD mismatch positions (top):")
    for k, v in top:
        print(f"   {k}  n={v}")
    print(f"== {tag} neighborhood (39329715-39329725) base,BQ counts:")
    for p in range(39329715, 39329726):
        tot = sum(nb_counts[p].values())
        alts = {f"{b}@{q}": c for (b, q), c in nb_counts[p].items()
                if b not in "" and c > 0 and not (p == POS1 and b == REF)}
        print(f"   {p} depth={tot} base_counts={ {b: c for (b, q), c in nb_counts[p].items()} }")
    bam.close()