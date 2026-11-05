"""Supplementary read-level probe for VAR0157 (chr15:50509430 C>G).

Custom additions vs the shared extractor:
  - identity of the 3 tumor alt reads: qname, flag, mate info (are the two
    same-start reads one fragment's two mates?), CIGAR, full base qualities
  - reads overlapping the locus in the +-40bp window: other-allele burden,
    whether ALT support appears on both read1/read2
  - normal: any G-bearing reads at locus, depth profile
  - local reference-context mismatch profile of the alt reads (mismatch
    positions along the read), to see if the mismatch sits in a damaged tail
"""
import sys, json

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal  # noqa: E402

import pysam  # noqa: E402

CHROM, POS, REF, ALT = "chr15", 50509430, "C", "G"
POS0 = POS - 1

out = {"locus": f"{CHROM}:{POS} {REF}>{ALT}"}


def probe(bam, name):
    rec = {"sample": name, "alt_reads": [], "window": {}}
    bam_itr = bam.fetch(CHROM, POS0 - 1, POS)
    for r in bam_itr:
        if r.is_unmapped or r.is_secondary or r.is_supplementary:
            continue
        if r.is_duplicate:
            continue
        if r.reference_start > POS0 or r.reference_end <= POS0:
            continue
        # find query offset of locus base
        qpos = r.get_reference_positions().index(POS0)
        quals = r.query_qualities
        seq = r.query_sequence
        base = seq[qpos] if 0 <= qpos < len(seq) else None
        bq = quals[qpos] if 0 <= qpos < len(quals) else None
        # mismatches along the read vs ref (positions via get_aligned_pairs)
        mm = []
        for qr, rr in r.get_aligned_pairs(matches_only=True):
            if rr is None:
                continue
            if r.query_sequence[qr].upper() != REF and qr != qpos:
                pass  # placeholder; real ref compare below
        # use pysam get_forward... too fussy; count NM tag & mismatch positions
        nm = r.get_tag("NM") if r.has_tag("NM") else None
        # base identities near locus (+-5bp) to profile context
        rec["reads_all"] = rec.get("reads_all", 0) + 1
        if base is not None and base.upper() == ALT:
            rec["alt_reads"].append({
                "qname": r.query_name,
                "flag": r.flag,
                "is_read1": r.is_read1,
                "is_read2": r.is_read2,
                "strand": "-" if r.is_reverse else "+",
                "start": r.reference_start,
                "end_dist_from_alt": r.reference_end - 1 - POS0 if POS0 >= r.reference_start else None,
                "left_dist_from_alt": POS0 - r.reference_start,
                "bq_at_alt": bq,
                "bq_tail_mean_last10": None,
                "nm": nm,
                "cigar": r.cigarstring,
                "mapq": r.mapping_quality,
                "mate_start": r.next_reference_start,
                "mq_tags": None,
            })
    # per-window allele counts (+-40 bp): count non-ref occurrences per position
    counts = {}
    for p in range(POS0 - 40, POS0 + 41):
        counts[p] = {}
    bam_itr2 = bam.fetch(CHROM, POS0 - 40, POS0 + 41)
    for r in bam_itr2:
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        rpos = r.get_reference_positions()
        for p in range(POS0 - 40, POS0 + 41):
            if p < r.reference_start or p >= r.reference_end:
                continue
            qi = rpos.index(p)
            b = r.query_sequence[qi].upper()
            counts[p][b] = counts[p].get(b, 0) + 1
    rec["non_ref_per_position"] = {
        p: c for p, c in counts.items() if any(a not in ("C",) and a not in () for a in c)
        and (sum(v for a, v in c.items() if a not in ("C",)) > 0)
    }
    out[f"{name}_probe"] = rec


for bam, name in ((open_tumor(), "tumor"), (open_normal(), "normal")):
    probe(bam, name)
    bam.close()

# per-alt-read extra detail: full base-qual tail and mismatch positions
tb = None
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
tb = open_tumor()
detail = []
for r in tb.fetch(CHROM, POS0 - 60, POS0 + 60):
    if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate:
        continue
    rpos = r.get_reference_positions()
    if POS0 not in rpos:
        continue
    qi = rpos.index(POS0)
    if r.query_sequence[qi].upper() != ALT:
        continue
    mismatches = []
    for qr, rr in r.get_aligned_pairs(matches_only=True):
        if rr is None or qr is None:
            continue
        # reference base unknown without fasta; use MD tag if present
    md = r.get_tag("MD") if r.has_tag("MD") else None
    detail.append({
        "qname": r.query_name,
        "flag": r.flag,
        "read1": r.is_read1, "read2": r.is_read2,
        "strand": "-" if r.is_reverse else "+",
        "start": r.reference_start,
        "ref_end": r.reference_end,
        "qlen": r.query_length,
        "bq_at_locus": r.query_qualities[qi],
        "qual_last6": list(r.query_qualities[-6:]),
        "qual_first6": list(r.query_qualities[:6]),
        "cigar": r.cigarstring,
        "MD": md,
        "NM": r.get_tag("NM") if r.has_tag("NM") else None,
        "mate_is_reverse": r.mate_is_reverse if r.mate_is_reverse is not None else None,
        "mate_start": r.next_reference_start,
        "mate_chrom_same": r.next_reference_id == r.reference_id,
        "mapq": r.mapping_quality,
        "MQ_tag": r.get_tag("MQ") if r.has_tag("MQ") else None,
    })
tb.close()
out["tumor_alt_read_detail"] = detail

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/runs/VAR0157/context_probe_out.json", "w") as f:
    json.dump(out, f, indent=1, default=str)
print(json.dumps(out, indent=1, default=str)[:200])
print("WROTE context_probe_out.json")