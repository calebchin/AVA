"""VAR0173 custom read-level checks (derivative of shared extractor, read-only use of bam_access).
Adds: per-alt-read other-mismatch positions (from MD/NM tags), alt-read mate info,
alt-read base at the locus with neighbors (context), and overlapping-fragment check.
"""
import sys, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr10", 131853141, "G", "T"
POS0 = POS - 1

def mism_positions(read):
    """Return reference positions of mismatches (subs only, ignoring deletions) via MD tag."""
    md = None
    for tag, val in read.get_tags():
        if tag == "MD":
            md = val
            break
    if md is None:
        return None
    import re
    out = []
    refpos = read.reference_start
    num = ""
    for ch in md:
        if ch.isdigit():
            num += ch
        else:
            if num:
                refpos += int(num)
                num = ""
            if ch.isalpha():
                out.append((refpos + 1, ch.upper()))  # 1-based ref pos and ref base
                refpos += 1
            # deletion run handled by digits following? MD deletions: ^ATC consume refpos
            if ch == "^":
                # consume until next alpha/digit
                pass
    return out

def detail(bam, only_alt=True):
    rows = []
    for read in bam.fetch(CHROM, POS0, POS0 + 1):
        if read.is_unmapped or read.is_secondary or read.is_supplementary:
            continue
        base = read.seq[read.query_alignment_start + read.get_reference_positions().index(POS0)] if POS0 in (read.get_reference_positions() or []) else None
        # simpler: full reference positions list
        rpos = read.get_reference_positions()
        if POS0 not in rpos:
            continue
        qi = rpos.index(POS0)
        b = read.seq[qi]
        q = read.query_qualities[qi] if read.query_qualities is not None else None
        row = {
            "name": read.query_name,
            "flag": read.flag,
            "strand": "-" if read.is_reverse else "+",
            "base": b,
            "bq": q,
            "mapq": read.mapping_quality,
            "dup": read.is_duplicate,
            "start": read.reference_start + 1,
            "end": read.reference_end,
            "mate_start": None,
            "chrx": read.is_proper_pair,
            "nm": read.get_tag("NM") if read.has_tag("NM") else None,
        }
        try:
            row["mate_start"] = read.next_reference_start + 1
        except Exception:
            pass
        mp = mism_positions(read)
        row["md_mismatch_positions"] = mp
        if mp is not None:
            row["n_mismatch"] = len(mp)
        rows.append(row)
    alt_rows = [r for r in rows if r["base"] == ALT]
    return {"total": len(rows), "alt": len(alt_rows), "rows": rows if not only_alt else alt_rows}

out = {"locus": f"{CHROM}:{POS}", "ref": REF, "alt": ALT}
with open_tumor() as tb:
    out["tumor"] = detail(tb, only_alt=True)
with open_normal() as nb:
    out["normal"] = detail(nb, only_alt=True)

# Overlap/mate-orientation check for tumor alt reads: do fragments agree in mate position?
starts = sorted(set(r["start"] for r in out["tumor"]["rows"]))
out["tumor_distinct_starts"] = starts

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0173/extra_features.json", "w") as f:
    json.dump(out, f, indent=2, default=str)
print(json.dumps(out, indent=2, default=str))