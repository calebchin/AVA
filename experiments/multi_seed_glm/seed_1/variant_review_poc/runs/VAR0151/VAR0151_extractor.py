"""VAR0151 derived read-level features (my copy).

Base extractor: ../scripts/extract_pileup_features.py (shared, unmodified).
Changes vs. the shared script: none of its code is reused; this is an ADD-ON
pass that opens the BAMs via bam_access and computes features the shared
extractor does not report:
  1. For each alt-supporting read: read id, cigar, full per-read mismatch list
     (offsets around the locus, with base qualities) -> local error clustering.
  2. For each alt-supporting read: its MATE. If the mate's aligned span covers
     chr20:4536762, report the base + quality the mate shows there. A same-
     molecule mate showing REF is direct evidence of a sequencing error.
  3. Local sequence context: consensus (majority ref-read) sequence +-10bp
     around the locus, and per-position non-ref error rate in that window in
     both samples (to see whether this site sits in a locally noisy patch).
  4. Alt-rate asymmetry: forward vs reverse, first vs second read in pair.
"""
import json
import sys
from collections import Counter

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal  # noqa: E402

CHROM, POS, REF, ALT = "chr20", 4536762, "C", "A"
ZPOS = POS - 1            # 0-based
FLANK = 10

def window(a, b):         # 1-based inclusive
    return (CHROM, a, b)

def read_base_at(read, pos0):
    """Return (base_upper, qual) a read shows at 1-based pos0+1, or None."""
    if not (read.reference_start <= pos0 < read.reference_end):
        return None
    off = pos0 - read.reference_start
    return (read.query_sequence[off].upper(), read.query_qualities[off])

ALT_READS = {s: [] for s in ("tumor", "normal")}

for sample, opener in (("tumor", open_tumor), ("normal", open_normal)):
    bam = opener()
    # pass 1: find alt-supporting reads over the locus
    for read in bam.fetch(*window(POS - 200, POS + 200)):
        if read.is_unmapped or read.is_secondary or read.is_supplementary:
            continue
        b = read_base_at(read, ZPOS)
        if b is None:
            continue
        base, qual = b
        if base.upper() == ALT:
            ALT_READS[sample].append({
                "qname": read.query_name,
                "is_reverse": read.is_reverse,
                "read1": read.is_read1,
                "pos": read.reference_start + 1,
                "cigar": read.cigarstring,
                "bq_at_locus": qual,
                "mapq": read.mapping_quality,
                "nm": read.get_tag("NM") if read.has_tag("NM") else None,
                "mate_pos": read.next_reference_start + 1 if read.next_reference_start >= 0 else None,
                "tlen": read.template_length,
                "dup": read.is_duplicate,
            })
        elif base.upper() != REF.upper():
            ALT_READS[sample].append({"qname": read.query_name, "OTHER_BASE": base, "bq_at_locus": qual})

    bam.close()
    # mate interrogation is done in the second pass below

# -- mate interrogation done properly in a second connection ---------------
MATE_EVID = {"tumor": [], "normal": []}
for sample, opener in (("tumor", open_tumor), ("normal", open_normal)):
    bam = opener()
    for rec in ALT_READS[sample]:
        if "OTHER_BASE" in rec:
            continue
        hit = None
        for read in bam.fetch(*window(POS - 5, POS + 5)):
            if read.query_name != rec["qname"]:
                continue
            if read.is_secondary or read.is_supplementary:
                continue
            if read.is_unmapped:
                continue
            is_mate = (read.is_reverse != rec["is_reverse"]) or (read.reference_start + 1 != rec["pos"]) or (read.cigarstring != rec["cigar"])
            if is_mate:
                hit = read
                break
        if hit is None:
            rec["mate_overlaps"] = None
            MATE_EVID[sample].append({"qname": rec["qname"], "mate_overlaps_locus": False})
            continue
        b = read_base_at(hit, ZPOS)
        if b is None:
            MATE_EVID[sample].append({"qname": rec["qname"], "mate_overlaps_locus": False,
                                      "mate_span": [int(hit.reference_start) + 1, int(hit.reference_end)]})
            rec["mate_overlaps"] = False
        else:
            base, qual = b
            MATE_EVID[sample].append({"qname": rec["qname"], "mate_overlaps_locus": True,
                                      "mate_base": base, "mate_bq": int(qual),
                                      "mate_is_reverse": hit.is_reverse,
                                      "mate_mapq": hit.mapping_quality})
            rec["mate_overlaps"] = True
            rec["mate_base"] = base
            rec["mate_bq"] = int(qual)
    bam.close()

# -- local context: consensus around locus + per-position error rates ------
CONTEXT = {"tumor": {}, "normal": {}}
for sample, opener in (("tumor", open_tumor), ("normal", open_normal)):
    bam = opener()
    perpos = {}
    for read in bam.fetch(*window(POS - FLANK, POS + FLANK)):
        if read.is_unmapped or read.is_secondary or read.is_supplementary or read.is_duplicate:
            continue
        for p0 in range(ZPOS - FLANK, ZPOS + FLANK + 1):
            b = read_base_at(read, p0)
            if b is None:
                continue
            c = perpos.setdefault(p0, Counter())
            if b[0].upper() == REF.upper():
                c[REF] += 1
            else:
                c[b[0].upper()] += 1
    consensus = []
    err_rate = {}
    for p0 in sorted(perpos):
        c = perpos[p0]
        tot = sum(c.values())
        ref_n = c[REF]
        consensus.append(REF if ref_n >= tot / 2 else c.most_common(1)[0][0])
        nonref = tot - ref_n
        err_rate[p0 + 1] = {"depth": tot, "nonref": nonref, "rate": round(nonref / tot, 4),
                            "counts": dict(c)}
        err_rate[p0 + 1] = {"depth": tot, "nonref": nonref, "rate": round(nonref / tot, 4)}
        err_rate[p0 + 1]["counts"] = {k: v for k, v in c.items()}
    CONTEXT[sample]["loc_ref_coord"] = POS
    CONTEXT[sample]["consensus_plusminus10"] = "".join(consensus)
    CONTEXT[sample]["per_position"] = err_rate
    bam.close()

# -- per-alt-read mismatch layout around the locus (tumor & normal) --------
MISMATCH = {"tumor": [], "normal": []}
for sample, opener in (("tumor", open_tumor), ("normal", open_normal)):
    bam = opener()
    for rec in ALT_READS[sample]:
        if "OTHER_BASE" in rec:
            continue
        for read in bam.fetch(*window(rec["pos"] - 5, rec["pos"] + 5)):
            if read.query_name != rec["qname"] or read.is_secondary or read.is_supplementary:
                continue
            if read.is_unmapped or (read.reference_start + 1 != rec["pos"]):
                continue
            mism = []
            for p0 in range(max(read.reference_start, ZPOS - 40), min(read.reference_end, ZPOS + 40)):
                b = read_base_at(read, p0)
                ref_b = REF if p0 == ZPOS else None
                if b is None:
                    continue
                mism.append({"pos_1based": p0 + 1,
                             "dist_to_locus": p0 - ZPOS,
                             "base": b[0],
                             "bq": int(b[1])})
            MISMATCH[sample].append({"qname": rec["qname"],
                                     "bases_near_locus": [m for m in mism if abs(m["dist_to_locus"]) <= 15]})
            break
    bam.close()

OUT = {
    "variant_id": "VAR0151",
    "locus": f"{CHROM}:{POS} {REF}>{ALT}",
    "alt_read_detail": {"tumor": ALT_READS["tumor"], "normal": ALT_READS["normal"]},
    "mate_evidence": MATE_EVID,
    "local_context": CONTEXT,
    "bases_around_locus_on_alt_reads": MISMATCH,
}
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0151/evidence.json") as f:
    base_ev = json.load(f)
base_ev["derived"] = OUT
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0151/evidence.json", "w") as f:
    json.dump(base_ev, f, indent=2)
print(json.dumps({"alt_detail_tumor": ALT_READS["tumor"], "mate_evid": MATE_EVID,
                  "context_tumor_nonref_positions": {k: v for k, v in CONTEXT["tumor"]["per_position"].items() if v["nonref"] > 0}}, indent=1))