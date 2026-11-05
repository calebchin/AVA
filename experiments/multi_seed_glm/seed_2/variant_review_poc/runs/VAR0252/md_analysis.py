"""Exact per-read mismatch analysis via MD tag alignment to the reference.
For every primary read at chr5:67282064 (tumor + normal): NM tag, MD-derived
mismatch positions (1-based), and for alt reads the BQ at those mismatch positions.
MD parse spec: numbers = matches, letters = mismatches, ^X = deleted ref base."""
import json, re, sys, statistics as st
from collections import Counter
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CHROM, POS0 = "chr5", 67282064 - 1
REF, ALT = "C", "T"

def md_mismatch_positions(md, ref_start):
    """Return list of 1-based reference positions of substitutions (MD letters)."""
    pos = ref_start  # 0-based current ref pos
    mism = []
    for num, sub, ins in re.findall(r"(\d+|(\d+)?([ACGTNacgtn])+|\^[ACGTNacgtn]+)", md):
        pass
    # simpler token parse
    tokens = re.findall(r"\d+|[A-Za-z]+", md)
    pos = ref_start
    for t in tokens:
        if t[0].isdigit():
            pos += int(t)
        elif t[0] == "^":
            pos += len(t) - 1
        else:
            for ch in t:
                if ch in "ACGTN":
                    mism.append(pos)  # 0-based
                    pos += 1
            pos -= len(t)
            pos += len(t)
            # handled per char above
    # recompute carefully char by char
    mism = []
    pos = ref_start
    for t in tokens:
        if t[0].isdigit():
            pos += int(t)
        elif t[0] == "^":
            pos += len(t)
        else:
            for ch in t:
                mism.append(pos)
                pos += 1
    return [m for m in mism]  # 0-based

out = {}
for opener, tag in ((bam_access.open_tumor, "tumor"), (bam_access.open_normal, "normal")):
    recs, last = None, None
    for attempt in range(6):
        bam = opener()
        try:
            recs = []
            for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                                  max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
                if col.reference_pos != POS0:
                    continue
                for pr in col.pileups:
                    aln = pr.alignment
                    if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                        continue
                    qp = pr.query_position
                    base = aln.query_sequence[qp].upper() if (qp is not None and aln.query_sequence) else None
                    try:
                        nm = int(aln.get_tag("NM"))
                    except KeyError:
                        nm = None
                    try:
                        md = aln.get_tag("MD")
                    except KeyError:
                        md = None
                    row = {"base": base, "qlen": aln.query_length,
                           "mapq": aln.mapping_quality, "strand": "-" if aln.is_reverse else "+",
                           "nm": nm, "md": md,
                           "ref_start_1based": aln.reference_start + 1}
                    if md:
                        mm = md_mismatch_positions(md, aln.reference_start)
                        row["md_mism_positions_1based"] = [m + 1 for m in mm]
                        row["n_md_mism"] = len(mm)
                        if base == ALT and aln.query_qualities is not None:
                            q2r = {}
                            for q, r in aln.get_aligned_pairs(matches_only=True):
                                if r is not None:
                                    q2r[r] = q
                            row["md_mism_bq"] = [aln.query_qualities[q2r[m]] for m in mm if m in q2r]
                            row["end_dist_of_md_mism"] = [min(q2r[m], aln.query_length - 1 - q2r[m]) for m in mm if m in q2r]
                    recs.append(row)
            break
        except Exception as e:
            last = e; recs = None
        finally:
            try: bam.close()
            except Exception: pass
        import time; time.sleep(4)
    if recs is None:
        raise SystemExit(f"{tag}: failed: {last}")
    out[tag] = recs

summary = {}
for tag, rows in out.items():
    ref = [r for r in rows if r["base"] == REF]
    alt = [r for r in rows if r["base"] == ALT]
    summary[tag] = {
        "n": len(rows), "ref_n": len(ref), "alt_n": len(alt),
        "ref_nm_hist": dict(Counter(r["nm"] for r in ref)),
        "ref_md_mism_hist": dict(Counter(r.get("n_md_mism") for r in ref)),
        "alt_detail": alt,
    }

path = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0252/md_mismatch_census.json"
with open(path, "w") as fh: json.dump({"summary": summary, "rows": out}, fh, indent=2)
print(json.dumps(summary, indent=2))
