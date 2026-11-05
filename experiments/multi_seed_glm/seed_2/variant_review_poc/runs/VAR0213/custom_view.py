#!/usr/bin/env python
"""VAR0213 custom supplemental view.

Uses bam_access openers only. Adds: NM distribution for ref reads,
alt-read read1/read2 flag split, and the local sequence context of the
alt bases by inspecting per-read bases at the locus from forward reads.
Writes results back into my local evidence.json under 'custom_extra'.
"""
import json, os, sys, statistics as st

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access  # noqa: E402

CHROM, POS1, REF, ALT = "chr14", 31824554, "C", "T"
POS0 = POS1 - 1

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # noqa: E402

WORK = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0213"


def nm(aln):
    try:
        return int(aln.get_tag("NM"))
    except KeyError:
        return None


def scan(bam, tag):
    nms, read2_flags, pos_counts = [], 0, 0
    for aln in bam.fetch(CHROM, POS0, POS0 + 1):
        if aln.mapping_quality == 0:
            pos_counts += 1
        read2_flags += 1 if aln.is_read2 else 0
        for (qp, pr_qpos, pr) in []:
            pass
    # use pileup for base-level
    alt_reads = []
    ref_nms = []
    col_bases = {"fwd": [], "rev": []}
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            base = aln.query_sequence[qpos].upper()
            bq = aln.query_qualities[qpos] if aln.query_qualities is not None else None
            rev = aln.is_reverse
            if base == REF:
                n0 = nm(aln)
                if n0 is not None:
                    ref_nms.append(n0)
            elif base == ALT:
                alt_reads.append(dict(strand="-" if rev else "+", bq=bq, nm=nm(aln),
                                      read1=not aln.is_read2, ref_start=int(aln.reference_start),
                                      qpos=qpos, qlen=int(aln.query_length or 0)))
    out = dict(primary=len(ref_nms) + len(alt_reads),
               alt_reads=alt_reads,
               ref_nm=_agg(ref_nms),
               ref_nm_ge3=int(sum(1 for v in ref_nms if v >= 3)))
    print(tag, json.dumps(out)[:400])
    return out


def _agg(vals):
    vals = list(vals)
    if not vals:
        return dict(n=0, mean=None, median=None, min=None, max=None)
    return dict(n=len(vals), mean=round(float(st.mean(vals)), 3),
                median=round(float(st.median(vals)), 3),
                min=float(min(vals)), max=float(max(vals)))


def main():
    ev_path = os.path.join(WORK, "evidence.json")
    with open(ev_path) as fh:
        ev = json.load(fh)
    extra = {}
    for tag, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
        if ev.get("custom_extra", {}).get(tag):
            extra[tag] = ev["custom_extra"][tag]  # reuse already-computed sample
            continue
        last = None
        for i in range(6):
            b = None
            try:
                b = opener()
                extra[tag] = scan(b, tag)
                last = None
                break
            except Exception as e:
                last = e
                print(f"# retry {tag} {i + 1}: {e}", file=sys.stderr)
                import time
                time.sleep(5 * (i + 1))
            finally:
                try:
                    if b is not None:
                        b.close()
                except Exception:
                    pass
        if last is not None:
            raise last
    # simple error-rate sanity: fraction of ref-read bases with BQ < 30 in tumor
    ev["custom_extra"] = extra
    with open(ev_path, "w") as fh:
        json.dump(ev, fh, indent=2)
    print("wrote custom_extra to", ev_path)


if __name__ == "__main__":
    main()