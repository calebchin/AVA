"""VAR0202 mate check, corrected: locate each T-supporting read's mate by
next_reference_start / next_negative_reverse, and exclude the read itself."""
import importlib.util, json
import pysam

spec = importlib.util.spec_from_file_location(
    "bam_access",
    "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts/bam_access.py")
bam_access = importlib.util.module_from_spec(spec)
spec.loader.exec_module(bam_access)

ZPOS = 14419592 - 1
CHROM = "chr19"

fh = bam_access.open_tumor()
reads = [r for r in fh.fetch(CHROM, ZPOS, ZPOS + 1)
         if not (r.is_secondary or r.is_supplementary)]

def base_at(r, p0):
    for qp, rp in r.get_aligned_pairs():
        if rp == p0:
            if qp is None:
                return ("DEL", None)
            return (r.query_sequence[qp], r.query_qualities[qp])
    return (None, None)

out = []
for r in reads:
    b, q = base_at(r, ZPOS)
    if b != "T":
        continue
    mstart, mend = r.next_reference_start, r.reference_end  # rough window for mate
    mrev = r.is_reverse  # mate strand is opposite
    # fetch a window around the mate's expected start
    win_lo = max(0, mstart - 50)
    win_hi = mstart + 400
    cands = list(fh.fetch(CHROM, win_lo, win_hi))
    mate = None
    for c in cands:
        if c.query_name != r.query_name or c.is_supplementary or c.is_secondary:
            continue
        if c.reference_start == r.reference_start and c.is_reverse == r.is_reverse:
            continue  # the read itself (or another fragment aligned identically w/ same name & start? skip only identical-self)
        if c.reference_start == r.next_reference_start and c.is_reverse != r.is_reverse:
            if c.reference_end > r.next_reference_start and not c.is_read1 if hasattr(c, "is_read1") else True:
                mate = c
                break
    mate_obs = base_at(mate, ZPOS) if mate is not None else None
    out.append({
        "read_start": r.reference_start,
        "read_is_reverse": r.is_reverse,
        "read_is_read1": r.is_read1,
        "mate_expected_start": r.next_reference_start,
        "mate_found": mate is not None,
        "mate_is_reverse": (mate.is_reverse if mate else None),
        "mate_is_read1": (mate.is_read1 if mate else None),
        "mate_base_at_site": mate_obs,
        "read_base_at_site": [b, q],
    })

res = {"n_alt_reads": len(out), "pairs": out,
       "summary": {
           "mate_found": sum(1 for o in out if o["mate_found"]),
           "mate_ref_G": sum(1 for o in out if o["mate_base_at_site"] and o["mate_base_at_site"][0] == "G"),
           "mate_alt_T": sum(1 for o in out if o["mate_base_at_site"] and o["mate_base_at_site"][0] == "T"),
           "mate_other": sum(1 for o in out if o["mate_base_at_site"] and o["mate_base_at_site"][0] not in ("G", "T")),
           "mate_covers_site": sum(1 for o in out if o["mate_base_at_site"] and o["mate_base_at_site"][0] != (None,)),
       }}
json.dump(res, open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/runs/VAR0202/mate_check.json", "w"), indent=2)
print(json.dumps(res, indent=2))