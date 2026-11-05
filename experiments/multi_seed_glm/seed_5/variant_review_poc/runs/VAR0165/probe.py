"""Custom local probe for VAR0165 chr5:31087592 A>C.

Derives extra read-level features beyond the shared extractor:
  - per-strand alt fractions (strand-specific allele fraction)
  - read-cycle position (0-based and fractional) of the alt base
  - read sequence surrounding the alt base (+/-5bp) per alt read, to spot
    shared error motifs / homopolymers
  - other mismatched positions among alt reads vs ref-consensus bases
"""
import sys, os, json, statistics as st
import pysam

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr5", 31087592, "A", "C"
POS0 = POS1 - 1
CTX = 5

def probe(bam, label):
    out = {"sample": label, "alts": [], "ref_F": 0, "ref_R": 0, "alt_F": 0, "alt_R": 0,
           "other_F": 0, "other_R": 0, "ref_baseq_F": [], "ref_baseq_R": []}
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            seq = aln.query_sequence
            qual = aln.query_qualities
            base = seq[qpos].upper()
            bq = int(qual[qpos]) if qual is not None else None
            fwd = not aln.is_reverse   # query_position is already in read (original) orientation
            strand = "F" if fwd else "R"
            # NOTE: query_sequence is the read as stored (reverse-complemented back to
            # reference orientation in modern BAMs). is_reverse tells original strand.
            rec = {"sample": label, "base": base, "strand": strand, "bq": bq,
                   "mapq": int(aln.mapping_quality), "qpos": qpos, "qlen": aln.query_length}
            if base == ALT:
                qlen = aln.query_length or len(seq)
                lo, hi = max(0, qpos - CTX), min(len(seq), qpos + CTX + 1)
                rec["ctx"] = seq[lo:hi]
                rec["ctx_qual"] = [int(x) for x in qual[lo:hi]] if qual is not None else None
                rec["cycle_frac"] = round(qpos / max(1, qlen - 1), 3)
                # mismatches to reference along read (via aligned pairs)
                mm = []
                try:
                    for qp, rp, rb, qb in aln.get_aligned_pairs(with_seq=True):
                        if qp is None or rp is None:
                            continue
                        if qb is None:
                            continue
                        qb = qb.upper()
                        rb = rb.upper()
                        if qb != rb:
                            mm.append({"rp": rp + 1, "ref": rb, "alt_read": qb,
                                       "bq": int(qual[qp]) if qual is not None else None,
                                       "cycle": qp})
                except Exception as e:
                    rec["mm_err"] = str(e)
                rec["mismatches"] = mm
                out["alts"].append(rec)
                out["alt_" + strand] += 1
            elif base == REF:
                out["ref_" + strand] += 1
                if bq is not None:
                    out["ref_baseq_" + strand].append(bq)
            else:
                out["other_" + strand] += 1
    # alt fraction among each strand's primary calls
    for s in ("F", "R"):
        alt = out["alt_" + s]
        denom = alt + out["ref_" + s] + out["other_" + s]
        out["alt_frac_" + s] = round(alt / denom, 4) if denom else None
        out["ref_denom_" + s] = denom
    out["ref_bq_med_F"] = round(st.median(out["ref_baseq_F"]), 1) if out["ref_baseq_F"] else None
    out["ref_bq_med_R"] = round(st.median(out["ref_baseq_R"]), 1) if out["ref_baseq_R"] else None
    return out

res = [probe(bam_access.open_tumor(), "tumor"), probe(bam_access.open_normal(), "normal")]
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0165/probe_out.json", "w") as f:
    json.dump(res, f, indent=1)

for s in res:
    print(f"== {s['sample']} ==")
    print(f"  refF={s['ref_F']} refR={s['ref_R']} altF={s['alt_F']} altR={s['alt_R']} otherF={s['other_F']} otherR={s['other_R']}")
    print(f"  alt_frac_fwd={s['alt_frac_F']} alt_frac_rev={s['alt_frac_R']} (denominators {s['ref_denom_F']}/{s['ref_denom_R']})")
    print(f"  ref BQ median: fwd={s['ref_bq_med_F']} rev={s['ref_bq_med_R']}")
    for a in s["alts"]:
        print(f"   altB {a['base']} strand={a['strand']} bq={a['bq']} mapq={a['mapq']} qpos={a['qpos']}/{a['qlen']} cycle_frac={a['cycle_frac']} ctx={a.get('ctx')} n_mm={len(a.get('mismatches', []))}")
        for m in a.get("mismatches", []):
            print(f"       mm {m}")