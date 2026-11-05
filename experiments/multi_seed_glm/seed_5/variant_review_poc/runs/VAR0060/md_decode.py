import re, sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

POS0 = 37614557  # 0-based variant position

def parse_md(md):
    """Return list of (ref_offset_from_start, ref_base) mismatch entries."""
    out = []
    moff = 0
    for tok in re.findall(r"[0-9]+|[ACGTN]|\^[A-Z]+", md):
        if tok.isdigit():
            moff += int(tok)
        elif tok.startswith("^"):
            moff += len(tok) - 1  # deletion; positions of deleted bases
        else:
            out.append((moff, tok))
            moff += 1
    return out

for bam, tag in ((bam_access.open_tumor(), "tumor"), (bam_access.open_normal(), "normal")):
    for col in bam.pileup("chr15", POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1000000, min_base_quality=0, ignore_overlaps=False):
        for pr in col.pileups:
            aln = pr.alignment
            if pr.query_position is None:
                continue
            if aln.query_sequence[pr.query_position].upper() != "A":
                continue
            start = int(aln.reference_start)
            md = aln.get_tag("MD") if aln.has_tag("MD") else None
            nm = int(aln.get_tag("NM")) if aln.has_tag("NM") else None
            print(tag, aln.query_name[:35], "strand", "-" if aln.is_reverse else "+",
                  "start", start, "var_refpos1b", start + pr.query_position,
                  "nm", nm, "md", md)
            if md:
                # walk cigar to map ref offsets -> read qpos
                qpos = 0
                roff = 0
                cmap = {}
                for op, ln in aln.cigartuples:
                    if op in (0, 7, 8):
                        for i in range(ln):
                            cmap[roff + i] = qpos + i
                        roff += ln; qpos += ln
                    elif op in (1, 4):
                        qpos += ln
                    elif op in (2, 3):
                        roff += ln
                for off, refb in parse_md(md):
                    if off in cmap:
                        qp = cmap[off]
                        bq = int(aln.query_qualities[qp]) if aln.query_qualities is not None else None
                        enddist = min(qp, len(aln.query_sequence) - 1 - qp)
                        rp1 = start + off + 1
                        var_tag = " <-- VARIANT" if rp1 == POS0 + 1 else ""
                        print("    mm 1based refpos", rp1, "ref", refb, "read",
                              aln.query_sequence[qp].upper(), "bq", bq,
                              "end_dist", enddist, var_tag)
                    else:
                        print("    mm 1based refpos", start + off + 1, "ref", refb, "(insertion-opposite)")
    bam.close()