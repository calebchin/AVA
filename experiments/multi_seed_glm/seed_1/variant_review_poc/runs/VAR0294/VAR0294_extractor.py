#!/usr/bin/env python
"""Modified extractor copy for VAR0294 (my own working dir).
Changes vs the shared script:
  - fetches reads directly with bam.fetch at the locus (instead of pileup) so I can
    dump full per-read detail (qname, cigar, mate, all mismatches vs ref via MD tag)
  - reports per-read mismatch positions and nearby-context mismatches for alt reads
  - dumps the local reference sequence context +/-10bp via get_reference_sequence
  - checks whether the two same-ref_start alt reads are read1/read2 of one fragment
    or PCR duplicates (identical sequence, same coordinates, not flagged dup)
"""
import os, sys, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access
import pysam

CHROM, POS0, REF, ALT = "chr22", 24192915 - 1, "G", "T"

def md_mismatch_positions(start, md_tag, cigar):
    """Return 0-based reference positions of mismatches implied by the MD tag."""
    pats, out, ref, num = [], [], start, ""
    for c in md_tag:
        if c.isdigit():
            num += c
        else:
            ref += num and int(num) or 0
            ref_sofar = int(num) if num else 0
            ref += ref_sofar
            break
    pos = start
    i = 0
    for c in md_tag:
        if c.isdigit():
            pos += int(c)
        elif c.isalpha():
            out.append(pos)
            pos += 1
        else:
            break
    return out

def read_detail(alns, label):
    rows = []
    for a in alns:
        if a.is_unmapped or a.is_secondary or a.is_supplementary:
            continue
        qpos = None
        ref_aln = a.get_aligned_pairs(matches_only=False)  # tuples are (query_pos, ref_pos)
        for q, p in ref_aln:
            if p == POS0 and q is not None:
                qpos = q
                break
        base = bq = None
        if qpos is not None and a.query_sequence:
            base = a.query_sequence[qpos].upper()
            if a.query_qualities:
                bq = int(a.query_qualities[qpos])
        try:
            md = a.get_tag("MD")
        except KeyError:
            md = None
        mism = md_mismatch_positions(a.reference_start, md, a.cigartuples) if md else []
        rows.append(dict(
            label=label, qname=a.query_name, base=base, bq=bq,
            strand="-" if a.is_reverse else "+",
            mapq=int(a.mapping_quality),
            ref_start=int(a.reference_start),
            cigar=a.cigarstring,
            md=md, nm=(int(a.get_tag("NM")) if a.has_tag("NM") else None),
            end_dist=(min(qpos, len(a.query_sequence) - 1 - qpos) if qpos is not None else None),
            read1=bool(a.is_read1), read2=bool(a.is_read2),
            mate_start=(int(a.next_reference_start) if a.next_reference_start >= 0 else None),
            tlen=int(a.template_length), dup=bool(a.is_duplicate), qcfail=bool(a.is_qcfail),
            mism_positions=sorted(p - POS0 for p in mism),  # relative to locus
            query_seq=(a.query_sequence[qpos - 15: qpos + 16] if qpos is not None and qpos >= 15 else None),
        ))
    return rows

out = {"locus": f"{CHROM}:{POS0+1} {REF}>{ALT}"}
for tag, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    alns = list(bam.fetch(CHROM, POS0, POS0 + 1))
    rows = read_detail(alns, tag)
    alt_rows = [r for r in rows if r["base"] == ALT]
    ref_rows = [r for r in rows if r["base"] == REF]
    # reference context
    ctx = bam.get_reference_sequence(CHROM, POS0 - 10, POS0 + 11).upper() if hasattr(bam, "get_reference_sequence") else None
    out[tag] = dict(
        n_fetch=len(alns),
        alt_rows=alt_rows, ref_rows=ref_rows,
        context_minus10_plus10=ctx,
        ref_center=ctx[10] if ctx else None,
    )
    bam.close()

json.dump(out, open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0294/deep.json", "w"), indent=2)

# concise print
for tag in ("tumor", "normal"):
    d = out[tag]
    print(f"== {tag}: fetched {d['n_fetch']} reads; context={d['context_minus10_plus10']} (center={d['ref_center']})")
    for r in d["alt_rows"]:
        print(f"  ALT {r['qname']} {r['strand']} bq={r['bq']} mq={r['mapq']} start={r['ref_start']} r1={r['read1']} r2={r['read2']} mate={r['mate_start']} tlen={r['tlen']} cigar={r['cigar']} md={r['md']} nm={r['nm']} endd={r['end_dist']} dup={r['dup']} mism(rel)={r['mism_positions']} ctxseq={r['query_seq']}")
    print(f"  ... {len(d['ref_rows'])} ref reads")