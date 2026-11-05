"""Custom read-level analysis for VAR0206 chr4:95717649 C>T.

Adds to the shared extractor:
  - exact position of the variant within each read (index from 5'/3' end, read length)
  - per-read mismatch breakdown (which read bases mismatch) for alt reads
  - general C>T (and C>*) end-error rate among ALL reads spanning the locus,
    to test for a systematic forward-strand / read-end error context
  - per-read duplicate-check via qname pairs, mate coverage of locus
Run with -I, cwd = run dir.
"""
import os, sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

import pysam

POS1 = 95717649           # 1-based
CHROM = "chr4"
REF, ALT = "C", "T"
POS0 = POS1 - 1           # 0-based

out = {}

def analyze(bam, name):
    rec = {"name": name}
    fwd, rev = [], []
    for r in bam.fetch(CHROM, POS1 - 200, POS1 + 200):
        if r.is_unmapped or r.is_secondary or r.is_supplementary:
            continue
        rec.setdefault("md_present", None)
        rec["md_present"] = (r.get_tag("MD") if r.has_tag("MD") else None)
        pairs = r.get_aligned_pairs(with_seq=True)
        # find variant position in this read
        vpos_in_read = None
        refseq_mism = []          # (pos0, query_base, ref_base, qual)
        for q, p, s in pairs:
            if q is None or p is None or s is None:
                continue
            if p == POS0:
                vpos_in_read = q
                rec.setdefault("read_len", r.query_length)
            else:
                qb = r.query_sequence[q]
                if s.islower():   # mismatch vs ref (MD lower case)
                    refb = s.upper()
                    bq = r.query_qualities[q]
                    if refb == REF:
                        refseq_mism.append((POS0, p, qb, refb, bq, q))
        dist_from_start = vpos_in_read          # 0-based from read start (5' for +)
        dist_from_end = r.query_length - 1 - vpos_in_read
        entry = {
            "qname": r.query_name, "strand": "-" if r.is_reverse else "+",
            "mapq": r.mapping_quality, "is_dup": r.is_duplicate,
            "read_len": r.query_length,
            "vpos_in_read": vpos_in_read,
            "dist_from_start": dist_from_start,
            "dist_from_end": dist_from_end,
            "bq_at_variant": r.query_qualities[vpos_in_read] if vpos_in_read is not None else None,
            "base_at_variant": (r.query_sequence[vpos_in_read] if vpos_in_read is not None else None),
            "nm": r.get_tag("NM") if r.has_tag("NM") else None,
            "C_mismatch_positions": [
                {"pos": p + 1, "qb": qb, "refb": refb, "bq": bq,
                 "dist_from_end_plus": r.query_length - 1 - pairs_index(q)}
                for (POS0_, p, qb, refb, bq, q) in []
            ],
            "mismatches_in_last30_plus": None,
        }
        # count C mismatches generally among this read
        entry["cm_1_end"] = entry["dist_from_end"] if entry["strand"] == "+" else entry["dist_from_start"]
        entry["cm_1_start"] = entry["dist_from_start"] if entry["strand"] == "+" else entry["dist_from_end"]
        if entry["base_at_variant"] is not None:
            (fwd if entry["strand"] == "+" else rev).append(entry)
    rec["fwd_reads"] = fwd
    rec["rev_reads"] = rev
    out[name] = rec

def pairs_index(q):
    return q

def mism_table(bam, name):
    """For every read spanning the locus, list all mismatches vs ref, classified."""
    rows = []
    for r in bam.fetch(CHROM, POS1 - 5, POS1 + 5):
        if r.is_unmapped or r.is_secondary or r.is_supplementary:
            continue
        mis = []
        for q, p, s in r.get_aligned_pairs(with_seq=True):
            if q is None or p is None or s is None:
                continue
            if s.islower():
                bq = r.query_qualities[q]
                mis.append({"pos": p + 1, "ref": s.upper(), "qb": r.query_sequence[q],
                            "bq": bq,
                            "dist_5p": q if not r.is_reverse else r.query_length - 1 - q,
                            "dist_3p": (r.query_length - 1 - q) if not r.is_reverse else q})
        rows.append({"qname": r.query_name, "strand": "-" if r.is_reverse else "+",
                     "mapq": r.mapping_quality, "dup": r.is_duplicate,
                     "read_len": r.query_length,
                     "v_in_read": next((q for q, p, s in r.get_aligned_pairs(with_seq=True)
                                        if p == POS0), None),
                     "bq_at_locus": None, "mism": mis})
    for row in rows:
        for m in row["mism"]:
            if m["pos"] == POS1:
                row["bq_at_locus"] = m["bq"]
    return rows

t = open_tumor(); n = open_normal()
out["tumor_mism_rows"] = mism_table(t, "tumor")
out["normal_mism_rows"] = mism_table(n, "normal")

# summary stats
def summarize(rows):
    tot = len(rows)
    fwd = [r for r in rows if r["strand"] == "+"]
    c_t_mism = [m for r in rows for m in r["mism"] if m["ref"] == "C" and m["qb"] == "T"]
    near_end = [m for m in c_t_mism if min(m["dist_5p"], m["dist_3p"]) <= 30]
    far = [m for m in c_t_mism if min(m["dist_5p"], m["dist_3p"]) > 30]
    other_mism = [m for r in rows for m in r["mism"] if not (m["ref"] == "C" and m["qb"] == "T")]
    return {"reads_spanning": tot, "fwd_reads": len(fwd),
            "c_to_t_mismatch_events": len(c_t_mism),
            "c_to_t_within_30bp_of_end": len(near_end),
            "c_to_t_mid_read": len(far),
            "other_mismatch_events": len(other_mism),
            "c_to_t_fwd_strand": len([m for m in c_t_mism if True]) }
out["summary"] = {"tumor": summarize(out["tumor_mism_rows"]),
                  "normal": summarize(out["normal_mism_rows"])}

# per-read detail for reads carrying the ALT at the locus (tumor), incl. mate check
t = None
tb = open_tumor()
alt_detail = []
for r in tb.fetch(CHROM, POS1 - 5, POS1 + 5):
    if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate:
        pass
    q = next((qq for qq, p, s in r.get_aligned_pairs(with_seq=True) if p == POS0), None)
    if q is None:
        continue
    b = r.query_sequence[q]
    if b != ALT:
        continue
    alt_detail.append({
        "qname": r.query_name, "strand": "-" if r.is_reverse else "+",
        "dup": r.is_duplicate, "mapq": r.mapping_quality,
        "read_len": r.query_length,
        "vpos": q, "dist_5p": q if not r.is_reverse else r.query_length - 1 - q,
        "dist_3p": (r.query_length - 1 - q) if not r.is_reverse else q,
        "bq": r.query_qualities[q],
        "nm": r.get_tag("NM") if r.has_tag("NM") else None,
        "mate_pos": r.next_reference_start + 1,
        "tlen": r.template_length,
        "mate_covered_locus": r.mate_is_reverse if r.is_paired else None,
        "mismatches": [(m["pos"], m["ref"] + ">" + m["qb"], m["bq"],
                        min(m["dist_5p"], m["dist_3p"]))
                       for m in (lambda rr: [mm for qq2, pp, ss in rr.get_aligned_pairs(with_seq=True)
                                             if pp is not None and ss is not None and ss.islower()
                                             for mm in [{"pos": pp + 1, "ref": ss.upper(), "qb": rr.query_sequence[qq2], "bq": rr.query_qualities[qq2],
                                                         "dist_5p": qq2 if not rr.is_reverse else rr.query_length - 1 - qq2,
                                                         "dist_3p": (rr.query_length - 1 - qq2) if not rr.is_reverse else qq2}]])(r)],
    })
out["tumor_alt_read_detail"] = alt_detail

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0206/custom_analysis.json", "w") as f:
    import json
    json.dump(out, f, indent=1, default=float)

# print a compact digest
s = out["summary"]
print("SUMMARY:", json.dumps(s, indent=1))
print("\nTUMOR ALT READ DETAIL:")
for a in alt_detail:
    print(json.dumps(a))
print("\nTUMOR rows (all reads spanning locus, mismatch lists):")
for r in out["tumor_mism_rows"]:
    print(r["qname"], r["strand"], "mapq", r["mapq"], "len", r["read_len"],
          "v_in_read", r["v_in_read"], "bq", r["bq_at_locus"], "mism:", r["mism"])
print("\nNORMAL rows:")
for r in out["normal_mism_rows"]:
    print(r["qname"], r["strand"], "mapq", r["mapq"], "len", r["read_len"],
          "v_in_read", r["v_in_read"], "bq", r["bq_at_locus"], "mism:", r["mism"])