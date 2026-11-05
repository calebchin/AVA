import sys, os, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CHROM, POS0, POS1 = "chr7", 42794969, 42794970

def scan(handle, name):
    alt_reads = []
    other_mismatch_pos_frac = []
    for col in handle.pileup(CHROM, POS0, POS1, truncate=True, stepper="nofilter",
                             max_depth=100000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            if qpos is None: continue
            base = aln.query_sequence[qpos].upper()
            row = dict(sample=name, base=base, qpos=qpos, qlen=aln.query_length)
            if base == "C":
                # positions of mismatches vs reference within this read's aligned span
                mms = []
                seq = aln.query_sequence
                refpos = aln.reference_start
                cig = aln.cigartuples or []
                qi = 0
                for op, l in cig:
                    if op == 0:
                        for k in range(l):
                            rp = refpos + k
                            if rp != POS0 and seq[qi+k].upper() != "?" and rp >= 0:
                                mms.append((rp, qi+k))
                        qi += l
                    elif op == 1:
                        qi += l
                    elif op == 2:
                        mms.append((refpos + 0, None))
                    elif op == 4:
                        qi += l
                # count only real mismatches (any base); can't know ref bases here without reference,
                # so just report read identity to ref via NM proxy above. Record extra-MM layout instead:
                row["aligned_span"] = (aln.reference_start, aln.reference_end)
                alt_reads.append(row)
    return alt_reads

for name, h in (("tumor", bam_access.open_tumor()), ("normal", bam_access.open_normal())):
    rows = scan(h, name)
    print(json.dumps({"sample": name, "n_alt_reads": len(rows),
                      "spans": [r["aligned_span"] for r in rows][:50]}))
