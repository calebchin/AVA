# Custom read-level view for VAR0028 (chr7:129657419 A>C) written by adjudicator.
# Reads alignment files only via the shared bam_access helper; writes nothing outside this dir.
import sys, os, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
import pysam

CHROM, POS1, REF, ALT = "chr7", 129657419, "A", "C"
POS0 = POS1 - 1

def ref_seq_of(f):
    # try to get reference base from the pileup consensus instead: use reads' most common base
    return None

out = {"tumor": [], "normal": []}
for name, opener in (("tumor", open_tumor), ("normal", open_normal)):
    f = opener()
    for r in f.fetch(CHROM, POS0, POS1 + 1):
        if r.is_unmapped or r.is_secondary or r.is_supplementary:
            continue
        seq = r.query_sequence
        qual = r.query_qualities
        pairs = r.get_aligned_pairs(with_seq=True)
        base = None; bq = None
        for qpos, rpos, rb in pairs:
            if rpos == POS0 and qpos is not None:
                base = seq[qpos]; bq = qual[qpos]
        # collect mismatch positions vs reference within read (relative to read start)
        mm = []
        for qpos, rpos, rb in pairs:
            if qpos is None or rpos is None:
                continue
            try:
                if seq[qpos].upper() != rb.upper():
                    mm.append(rpos - POS0)  # offset rel to site (bp)
            except Exception:
                pass
        out[name].append({
            "start": r.reference_start,
            "strand": "-" if r.is_reverse else "+",
            "base": base,
            "bq": bq,
            "mapq": r.mapping_quality,
            "nm": r.get_tag("NM") if r.has_tag("NM") else None,
            "is_dup": r.is_duplicate,
            "mate_start": r.next_reference_start,
            "mismatch_offsets_rel_site": mm,
            "tlen": r.template_length,
        })
    f.close()

summary = {}
for name, rows in out.items():
    n = len(rows)
    alt_rows = [x for x in rows if x["base"] == ALT]
    ref_rows = [x for x in rows if x["base"] == REF]
    summary[name] = {
        "n_primary": n,
        "alt_n": len(alt_rows),
        "ref_n": len(ref_rows),
        "other": n - len(alt_rows) - len(ref_rows),
        "alt_rows": alt_rows,
        "dup_total": sum(1 for x in rows if x["is_dup"]),
        "mismatch_offset_hist_all_reads": sorted(
            {(x["mismatch_offsets_rel_site"].count(o), o) for x in rows for o in x["mismatch_offsets_rel_site"]}
        )[:0] or None,
    }
    from collections import Counter
    hist = Counter()
    for x in rows:
        for o in x["mismatch_offsets_rel_site"]:
            hist[o] += 1
    summary[name]["mismatch_offset_hist"] = dict(hist)
    # nearby alt-supporting mismatch cluster anywhere in reads (within +/-10bp)
    nearby = {o: c for o, c in hist.items() if -10 <= o <= 10}
    summary[name]["nearby_mismatch_hist"] = dict(sorted(nearby.items()))

with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "custom_view.json"), "w") as fh:
    json.dump({"calls": out, "summary": summary}, fh, indent=2)
print(json.dumps(summary, indent=2)[:4000])
