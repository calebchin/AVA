#!/usr/bin/env python
"""Full single-pass read census at chr5:67282064 for VAR0252.

For EVERY primary read at the locus, in ONE pileup pass so object identity holds:
base, BQ, MAPQ, strand, query length, CIGAR, NM tag, mate start/template length,
actual per-read mismatch count to the reference, and those mismatches' positions
relative to the read (to see if alt reads are short + mismatch-dense and where
the variant falls)."""
import json, sys, statistics as st
from collections import Counter
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CHROM, POS0 = "chr5", 67282064 - 1
REF, ALT = "C", "T"


def once(bam):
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
            b = aln.query_sequence[qp].upper() if (qp is not None and aln.query_sequence) else None
            try:
                nm = int(aln.get_tag("NM"))
            except KeyError:
                nm = None
            mm_rel = []
            for q, r in aln.get_aligned_pairs(matches_only=True):
                if r is None or q is None:
                    continue
                qb = aln.query_sequence[q].upper()
                if qb != REF and qb != ALT:
                    mm_rel.append([r + 1] + [q])
            row = {
                "base": b,
                "bq": int(aln.query_qualities[qp]) if (qp is not None and aln.query_qualities is not None) else None,
                "mapq": aln.mapping_quality,
                "strand": "-" if aln.is_reverse else "+",
                "qlen": aln.query_length,
                "cigar": aln.cigarstring,
                "nm_tag": nm,
                "n_other_mism": len(mm_rel),
                "ref_start_1based": aln.reference_start + 1,
                "mate_start_1based": (aln.next_reference_start + 1) if aln.next_reference_start >= 0 else None,
                "template_length": aln.template_length,
                "alt": b == ALT,
            }
            if b == ALT:
                row["other_mism"] = mm_rel
            rows.append(row)
    return rows


out = {}
for opener, tag in ((bam_access.open_tumor, "tumor"), (bam_access.open_normal, "normal")):
    rows, last = None, None
    for attempt in range(6):
        bam = opener()
        try:
            rows = once(bam)
            break
        except Exception as e:
            last = e
            rows = None
        finally:
            try:
                bam.close()
            except Exception:
                pass
        time.time.sleep(4)
    if rows is None:
        raise SystemExit(f"{tag}: failed after retries: {last}")
    out[tag] = rows

# summaries
summary = {}
for tag, rows in out.items():
    ref_rows = [r for r in rows if r["base"] == REF]
    alt_rows = [r for r in rows if r["base"] == ALT]
    oth_rows = [r for r in rows if r["base"] not in (REF, ALT)]
    summary[tag] = {
        "n": len(rows),
        "ref_qlen_hist": dict(Counter(r["qlen"] for r in ref_rows)),
        "alt_qlens": [r["qlen"] for r in alt_rows],
        "ref_nm_hist": {str(k): v for k, v in sorted(Counter(r["nm_tag"] for r in ref_rows).items(), key=lambda kv: (kv[0] is None, kv[0]))},
        "ref_n_other_mism_hist": {str(k): v for k, v in sorted(Counter(r["n_other_mism"] for r in ref_rows).items(), key=lambda kv: (kv[0] is None, kv[0]))},
        "alt_detail": alt_rows,
        "ref_template_len_median": st.median([abs(r["template_length"]) for r in ref_rows]) if ref_rows else None,
        "other_base_rows": oth_rows,
    }

path = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0252/locus_census.json"
with open(path, "w") as fh:
    json.dump({"summary": summary, "rows": out}, fh, indent=2)
print(json.dumps(summary, indent=2))