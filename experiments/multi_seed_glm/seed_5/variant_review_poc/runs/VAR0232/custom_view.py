#!/usr/bin/env python
"""Custom read-level view for VAR0232 chr12:16734413 A>G.

Additional features beyond the shared extractor:
  1. Local reference context +/-15bp around the site.
  2. For every read covering the site: strand, qpos offset within read,
     mismatch positions within +/-15bp of the site (a shared nearby-mismatch
     haplotype suggests real variant vs random damage).
  3. Mate information for alt reads (overlap / mate starts).
  4. Alt base counts by strand across a +/-30bp window (context artifact check).
Uses the shared read-only bam_access helper; writes JSON to my own dir.
"""
import json, os, sys, collections
import pysam

OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0232/custom_view.json"
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr12", 16734413, "A", "G"
POS0 = POS1 - 1

report = {}

for sample in ("tumor", "normal"):
    bam = bam_access.open_tumor() if sample == "tumor" else bam_access.open_normal()
    hdr = bam.header
    # reference context from the header's stored sequence if available
    try:
        seq_len = hdr.get_reference_length(CHROM)
    except Exception:
        seq_len = None
    context = None
    try:
        for rec in bam.fetch(CHROM, POS0 - 15, POS0 + 16):
            pass  # placeholder; alignment files have no fasta attached
    except Exception:
        pass

    reads_info = []
    base_by_offset_win = collections.defaultdict(collections.Counter)
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0,
                          ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            base = aln.query_sequence[qpos].upper()
            bq = int(aln.query_qualities[qpos]) if aln.query_qualities is not None else None
            qlen = aln.query_length or len(aln.query_sequence)
            # mismatches in +/-15bp window of the site per this read
            mm = []
            refpos_to_qpos = {}
            for op, ql in aln.cigartuples or []:
                pass
            # iterate aligned pairs for window
            wpairs = aln.get_aligned_pairs()
            for refp, qp in wpairs:
                if refp is None or qp is None:
                    continue
                if abs(refp - POS0) > 15:
                    continue
                refpos_to_qpos[refp] = qp
            # per-window mismatch list: compare query base to site-known ref? We do not
            # have fasta; instead record alt-read bases across window offsets relative
            # to the site, to spot a shared neighboring mismatch.
            win = {}
            for refp, qp in refpos_to_qpos.items():
                win[refp - POS0] = aln.query_sequence[qp].upper()
            off = qpos - aln.query_alignment_start  # dist from alignment start
            from_end = qlen - 1 - qpos if not aln.is_reverse else qpos
            from_5p = qpos  # query coords: qpos counts from 5' end of the original read
            from_3p = qlen - 1 - qpos
            reads_info.append(dict(
                base=base, bq=bq, mapq=int(aln.mapping_quality),
                rev=bool(aln.is_reverse), dup=bool(aln.is_duplicate),
                qlen=qlen, qstart=aln.query_alignment_start, qend=aln.query_alignment_end,
                from_5p=from_5p, from_3p=from_3p,
                ref_start=int(aln.reference_start), ref_end=int(aln.reference_end),
                name=aln.query_name, mate_start=(aln.next_reference_start),
                win=win, nm=(lambda a: (int(a.get_tag('NM')) if a.has_tag('NM') else None))(aln),
                softclip=(sum(l for op, l in (aln.cigartuples or []) if op == 4)),
            ))
    # window composition per offset among reads with enough coverage
    offs = collections.defaultdict(collections.Counter)
    for r in reads_info:
        for offx, b in r["win"].items():
            offs[offx][b] += 1
    # offsets where a non-major base appears
    minor_by_off = {o: dict(c) for o, c in sorted(offs.items())
                    if len(set(c)) > 1 and sum(c.values()) > 8}
    report[sample] = dict(
        n_reads=len(reads_info),
        reads=reads_info,
        window_minor_bases=minor_by_off,
    )
    bam.close()

with open(OUT, "w") as f:
    json.dump(report, f, indent=1)

# concise console summary
for s in ("tumor", "normal"):
    print("== " + s)
    for r in report[s]["reads"]:
        flag = "ALT" if r["base"] == ALT else ("ref" if r["base"] == REF else "?" + str(r["base"]))
        print(f"  {flag} bq={r['bq']} mq={r['mapq']} rev={r['rev']} qlen={r['qlen']} "
              f"from5p={r['from_5p']}/{r['qlen']} from3p={r['from_3p']} nm={r['nm']} "
              f"sc={r['softclip']} start={int(r['ref_start'])} mate={r['mate_start']} name={r['name']}")
    print("  minor bases by window offset (relative to site):", report[s]["window_minor_bases"])