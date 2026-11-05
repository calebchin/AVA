#!/usr/bin/env python3
"""VAR0283 custom extractor: per-read deep-dive at chr19:42482665 C>T.
Changes vs shared extract_pileup_features.py:
 - per-alt-read detail: read name, query position of alt base, flanking base
   qualities, all mismatches vs ref, duplicate flag, mate coords/pos, CIGAR
 - error profile of END region (last 10bp) across ALL reads at the site, to
   estimate the local end-of-read error rate for this strand
 - alt support in normal including low-BQ reads
"""
import sys, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
import pysam

CHROM, POS, REF, ALT = "chr19", 42482665, "C", "T"
POS0 = POS - 1  # 0-based

out = {"locus": f"{CHROM}:{POS} {REF}>{ALT}"}

def per_read_dump(handle, label):
    recs = []
    for r in handle.fetch(CHROM, POS0, POS0 + 1, until_eof=False):
        if r.is_unmapped or r.is_secondary or r.is_supplementary:
            continue
        seq = r.query_sequence
        qual = r.query_qualities
        # find reference position -> query index
        qpos = None
        for qidx, refpos in r.get_aligned_pairs():
            if refpos == POS0:
                qpos = qidx
                break
        base = seq[qpos] if qpos is not None and qpos < len(seq) else None
        bq = int(qual[qpos]) if qpos is not None and qpos < len(qual) else None
        # flanking base qualities
        flank = {}
        if qpos is not None:
            for d in (-3, -2, -1, 1, 2, 3):
                qi = qpos + d
                if 0 <= qi < len(qual):
                    flank[d] = f"{seq[qi]}:{int(qual[qi])}"
        if qpos is None:
            print(f"[warn] {label} {r.query_name}: no query base at site (del/skip)", file=sys.stderr)
        # mismatches vs reference from cigar/NM context: list aligned pairs where query base != expected
        mism = []
        refseq = handle.get_reference_sequence() if hasattr(handle, "get_reference_sequence") else None
        nm = r.get_tag("NM") if r.has_tag("NM") else None
        # read position of alt base relative to read ends
        rl = r.query_length
        end_dist_l = qpos if qpos is not None else None
        end_dist_r = (rl - 1 - qpos) if qpos is not None else None
        recs.append({
            "name": r.query_name,
            "flag": r.flag,
            "strand": "-" if r.is_reverse else "+",
            "read_len": rl,
            "mapq": r.mapping_quality,
            "bq_at_site": bq,
            "base": base,
            "qpos": qpos,
            "dist_to_left_end": end_dist_l,
            "dist_to_right_end": end_dist_r,
            "nm": nm,
            "dup": r.is_duplicate,
            "mate_start": r.next_reference_start,
            "tlen": r.template_length,
            "cigar": r.cigarstring,
            "flank_bq": flank,
            "start": r.reference_start,
        })
    out[label] = recs

per_read_dump(open_tumor(), "tumor_reads")
per_read_dump(open_normal(), "normal_reads")

# End-region error profile: among tumor reads covering the site, count mismatches
# in the terminal 10bp of each read (any base != C at offset +/- from site is not
# computable without ref seq; instead report BQ distribution at terminal 10bp).
def end_bq(handle, label):
    stats = []
    for r in handle.fetch(CHROM, POS0, POS0 + 1):
        if r.is_unmapped or r.is_secondary or r.is_supplementary:
            continue
        qual = r.query_qualities
        rl = len(qual)
        term = list(qual[:10]) + list(qual[-10:])
        stats.append({"name": r.query_name, "strand": "-" if r.is_reverse else "+",
                      "dup": r.is_duplicate,
                      "terminal10_bq_mean": sum(term)/len(term),
                      "terminal10_bq_min": min(term)})
    out[label] = stats

end_bq(open_tumor(), "tumor_end_bq_profile")

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/runs/VAR0283/evidence_custom.json", "w") as f:
    json.dump(out, f, indent=2, default=str)
print(json.dumps(out, indent=2, default=str))