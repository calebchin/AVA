"""Scratch investigation for VAR0292: where do the mates of alt-supporting reads align?
Also reports, for each alt read, the mate's base at the candidate locus if the mate
overlaps it (a real SNV has concordant mate support; a misalignment stack often has
mates mapping elsewhere or supporting REF elsewhere)."""
import json, sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS = "chr14", 105771432
POS0 = POS - 1
REF, ALT = "T", "C"


def mate_base_at_locus(m, bam):
    """Return (chrom, pos1, mapq, is_rev, base_at_locus or None, overlaps)."""
    chrom = bam.get_reference_name(m.reference_id) if m.reference_id is not None else None
    pos1 = int(m.reference_start) + 1 if m.reference_start >= 0 else None
    mapq = int(m.mapping_quality)
    rs, re_ = m.reference_start, m.reference_end
    overlaps = rs is not None and re_ is not None and rs <= POS0 < re_
    qbase = None
    if overlaps and m.query_sequence is not None and m.cigartuples is not None:
        rpos = m.reference_start
        qpos = 0
        for op, ln in m.cigartuples:
            if op == 4:                       # soft clip
                qpos += ln
            elif op in (0, 7, 8):             # M/=/X
                if rpos <= POS0 < rpos + ln:
                    qbase = m.query_sequence[qpos + (POS0 - rpos)].upper()
                    break
                rpos += ln; qpos += ln
            elif op == 1:                     # insertion
                qpos += ln
            elif op in (2, 3, 5, 6):          # D/N/S->skip ref advance for S handled above
                if op in (2, 3):
                    rpos += ln
    return dict(chrom=chrom, pos=pos1, mapq=mapq, is_rev=bool(m.is_reverse),
                base=qbase, overlaps=bool(overlaps))


out = {}
for tag, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    rows = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qp = pr.query_position
            if qp is None or aln.query_sequence is None:
                continue
            base = aln.query_sequence[qp].upper()
            rec = dict(base=base, strand="+" if not aln.is_reverse else "-",
                       mapq=int(aln.mapping_quality), name=aln.query_name,
                       ref_start=int(aln.reference_start) + 1,
                       tlen=int(aln.template_length))
            try:
                mate = bam.mate(aln)
            except (ValueError, KeyError):
                mate = None
            rec["mate"] = None if mate is None else mate_base_at_locus(mate, bam)
            rows.append(rec)
    bam.close()
    out[tag] = rows

with open("mate_check_out.json", "w") as fh:
    json.dump(out, fh, indent=2)

for tag in ("tumor", "normal"):
    print("===", tag)
    for r in out[tag]:
        m = r.get("mate")
        if m:
            mb = m["base"] if m["overlaps"] else "overlap?no"
            print(f"  {r['base']}/{r['strand']} self_q={r['mapq']} rs={r['ref_start']} "
                  f"mate={m['chrom']}:{m['pos']} mq={m['mapq']} "
                  f"matebase={mb} mstrand={'-' if m['is_rev'] else '+'}")
        else:
            print(f"  {r['base']}/{r['strand']} self_q={r['mapq']} rs={r['ref_start']} mate=UNAVAILABLE")