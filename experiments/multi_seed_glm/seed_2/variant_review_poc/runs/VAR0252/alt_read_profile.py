#!/usr/bin/env python
"""Single-pass per-alt-read mismatch profile for VAR0252 (tumor + normal).

One pileup at the locus; for each ALT read print every non-ref aligned base
across the whole read, plus mate/mapping detail. Everything comes from ONE
iteration so object identity is valid. Retries transient network reads.
"""
import json, sys, time
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CHROM, POS0 = "chr5", 67282064 - 1
REF, ALT = "C", "T"


def profile_once(bam):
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
            if b != ALT:
                continue
            other_mism = []
            for q, r in aln.get_aligned_pairs(matches_only=True):
                if r is None:
                    continue
                qb = aln.query_sequence[q].upper()
                if qb != REF and qb != ALT:
                    other_mism.append([r + 1, qb])
            rows.append({
                "ref_start_1based": aln.reference_start + 1,
                "length": aln.query_length,
                "strand": "-" if aln.is_reverse else "+",
                "mapq": aln.mapping_quality,
                "pos_in_read_from_5p": qp + 1,
                "cigar": aln.cigarstring,
                "template_length": aln.template_length,
                "next_ref_name": aln.next_reference_name,
                "next_ref_start_1based": (aln.next_reference_start + 1) if aln.next_reference_start >= 0 else None,
                "variant": [POS0 + 1, b],
                "other_mismatches": other_mism,
                "n_other_mismatches": len(other_mism),
            })
    return rows


out = {}
for opener, tag in ((bam_access.open_tumor, "tumor"), (bam_access.open_normal, "normal")):
    rows, last = None, None
    for attempt in range(6):
        bam = opener()
        try:
            rows = profile_once(bam)
            break
        except Exception as e:  # transient network/BGZF failure
            last = e
            rows = None
        finally:
            try:
                bam.close()
            except Exception:
                pass
        time.sleep(4)
    if rows is None:
        raise SystemExit(f"{tag}: failed after retries: {last}")
    out[tag] = rows

path = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0252/alt_read_detail.json"
with open(path, "w") as fh:
    json.dump(out, fh, indent=2)
print(json.dumps(out, indent=2))