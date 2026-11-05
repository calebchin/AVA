#!/usr/bin/env python
"""Scratch 5: mate-disambiguated mismatch analysis via pileup columns."""
import sys, json
from collections import Counter, defaultdict
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

POS0 = 127619598 - 1
HALF = 160
COLS = [-30, -26, -25, 22, 40, 59]
report = {}

for key, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    cols = defaultdict(list)   # refpos -> [(key, base, bq)]
    spans = {}                 # key -> (ref_end, mapq, nm)
    for col in bam.pileup("chr3", POS0 - HALF, POS0 + HALF + 1, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        p = col.reference_pos
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            if pr.query_position is None or aln.query_sequence is None:
                continue
            k = (aln.query_name, bool(aln.is_reverse))
            b = aln.query_sequence[pr.query_position].upper()
            bq = int(aln.query_qualities[pr.query_position]) if aln.query_qualities else None
            cols[p].append((k, b, bq))
            spans[k] = (int(aln.reference_end), int(aln.mapping_quality),
                        int(aln.get_tag("NM")) if aln.has_tag("NM") else None,
                        int(aln.reference_start), float(aln.query_length or 0))
    bam.close()
    modal = {p: Counter(b for _, b, _ in v).most_common(1)[0][0] for p, v in cols.items()}
    # per-read mismatches and locus base
    reads = defaultdict(list)
    locus_base = {}
    for p, v in cols.items():
        for k, b, bq in v:
            if b != modal[p]:
                reads[k].append((p - POS0, f"{modal[p]}>{b}", bq))
            if p == POS0:
                locus_base[k] = b
    # pileup counts at interesting columns, split by locus-base of the read
    col_by_locus = {}
    for off in COLS:
        p = POS0 + off
        cA = Counter(); cG = Counter()
        for k, b, bq in cols.get(p, []):
            (cA if locus_base.get(k) == "A" else cG)[b] += 1
        col_by_locus[off] = dict(
            all=dict(Counter(b for _, b, _ in cols.get(p, []))),
            from_locusA_reads=dict(cA), from_locusG_reads=dict(cG))
    alt_keys = [k for k in locus_base if locus_base[k] == "A"]
    ref_keys = [k for k in locus_base if locus_base[k] == "G"]
    frags = defaultdict(list)
    for k in alt_keys:
        frags[k[0]].append(k)
    # read-private check
    private_lines = []
    for fn, ks in frags.items():
        if len(ks) != 2:
            continue
        for off in sorted({m[0] for m in reads[ks[0]]} | {m[0] for m in reads[ks[1]]}):
            c1 = any(m[0] == off for m in reads[ks[0]])
            c2 = any(m[0] == off for m in reads[ks[1]])
            t1 = spans[ks[0]]; t2 = spans[ks[1]]
            o1 = t1[3] <= POS0 + off < t1[0]
            o2 = t2[3] <= POS0 + off < t2[0]
            private_lines.append(f"{fn[-8:]} off{off:+d}: read1(carry={c1},overlap={o1}) read2(carry={c2},overlap={o2})")
    n_alt_mm = sum(1 for k in alt_keys if reads[k])
    n_ref_mm = sum(1 for k in ref_keys if reads[k])
    report[key] = dict(
        alt_reads=len(alt_keys), ref_reads=len(ref_keys),
        alt_reads_with_extra=len(alt_keys) and n_alt_mm or 0,
        ref_reads_with_extra=n_ref_mm,
        column_stats=col_by_locus,
        alt_fragment_detail=[dict(name=fn[-8:], reads=[dict(
            strand="-" if k[1] else "+", mapq=spans[k][1], nm=spans[k][2],
            ref_start=spans[k][3], qlen=spans[k][4], mm=reads[k]) for k in sorted(ks)])
            for fn, ks in frags.items()],
        private_checks=private_lines)
    print(f"== {key} ==")
    print(f"alt reads {len(alt_keys)} (with extra mismatches {n_alt_mm}), ref reads {len(ref_keys)} (with extra {n_ref_mm})")
    for off, st in col_by_locus.items():
        print(f"  off {off:+d}: all={st['all']} from_locusA_reads={st['from_locusA_reads']} from_locusG_reads={st['from_locusG_reads']}")
    for d in report[key]["alt_fragment_detail"]:
        print("  frag", d["name"], json.dumps(d["reads"]))
    print("  private checks:", report[key]["private_checks"])

with open("VAR0098_mate_disambig.json", "w") as fh:
    json.dump(report, fh, indent=2)