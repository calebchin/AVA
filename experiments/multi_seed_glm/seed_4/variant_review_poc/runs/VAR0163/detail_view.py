#!/usr/bin/env python
"""Custom per-read detail for VAR0163 chr4:179201804 C>T (read-only pileup)."""
import os, sys, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr4", 179201804, "C", "T"
POS0 = POS1 - 1

def inspect(bam, name):
    out = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        n_alt = n_ref = 0
        nms_ref = []
        bqs_ref = []
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            rec = {"name": aln.query_name, "flag": aln.flag, "mapq": aln.mapping_quality,
                   "start": aln.reference_start}
            if qpos is None or aln.query_sequence is None:
                out.append(rec | {"base": None})
                continue
            base = aln.query_sequence[qpos].upper()
            bq = None
            if aln.query_qualities is not None:
                bq = int(aln.query_qualities[qpos])
            rec["base"] = base
            rec["bq"] = bq
            rec["rd_len"] = len(aln.query_sequence)
            rec["left_dist"] = qpos
            rec["right_dist"] = len(aln.query_sequence) - qpos - 1
            # neighbourhood bases +/-3bp around the site with their BQs
            ctx = {}
            for d in range(-4, 5):
                qq = qpos + d
                if 0 <= qq < len(aln.query_sequence):
                    ctx[POS1 + d] = aln.query_sequence[qq].upper()
            rec["ctx"] = ctx
            nm = None
            try:
                nm = aln.get_tag("NM")
            except KeyError:
                pass
            rec["nm"] = nm
            if base == ALT:
                n_alt += 1
                rec["is_alt"] = True
            elif base == REF:
                n_ref += 1
                rec["is_ref"] = True
                if nm is not None:
                    nms_ref.append(nm)
                if bq is not None:
                    bqs_ref.append(bq)
            out.append(rec)
        nms_ref.sort()
        bqs_ref.sort()
        print(f"== {name}: alt={n_alt} ref={n_ref}")
        if nms_ref:
            print(f"  ref NM dist: {json.dumps(nms_ref)}")
            print(f"  ref BQ min/med: {bqs_ref[0]} / {bqs_ref[len(bqs_ref)//2]}")
        for r in out:
            if r.get("is_alt"):
                print(f"  ALT read: {json.dumps(r)}")
        # low-BQ T calls in normal ref reads etc not separately needed

for path, opener in (("TUMOR", bam_access.open_tumor), ("NORMAL", bam_access.open_normal)):
    bam = opener()
    inspect(bam, path)
    bam.close()