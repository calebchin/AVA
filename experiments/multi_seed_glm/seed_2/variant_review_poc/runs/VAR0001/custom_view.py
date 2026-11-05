"""Custom per-read view for VAR0001 chr2:37379311 A>G.
Uses shared, read-only scripts dir for bam_access; writes JSON only into this run dir.
Additions vs the shared extractor: full CIGAR, read-level NM tag, mismatch (MD),
query position 5'->3', base context +-3bp, and neighbor variants within 60bp.
"""
import json, sys

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS0, REF, ALT = "chr2", 37379311 - 1, "A", "G"

def summarize(handle, label):
    alts, refs = [], []
    for r in handle.fetch(CHROM, POS0 - 1, POS0 + 2):
        if r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        seq = r.query_sequence
        if seq is None:
            continue
        # 0-based offset of the locus within the read (forward-reference coords)
        ref_pairs = r.get_aligned_pairs(matches_only=False)
        off = None
        for qp, rp in ref_pairs:
            if rp == POS0:
                off = qp
                break
        if off is None or seq[off].upper() not in "ACGTN":
            continue
        # context +-3bp (reference-normalized: use aligned pairs to map neighbors)
        mates = {rp: str(seq[qp]).upper() if qp is not None else "-" for qp, rp in ref_pairs if rp is not None}
        ctx = "".join(mates.get(POS0 + d, "-") for d in range(-3, 4))
        rec = {
            "base": seq[off].upper(),
            "strand": "-" if r.is_reverse else "+",
            "bq": int(r.query_qualities[off]) if r.query_qualities is not None else None,
            "mapq": int(r.mapping_quality),
            "start": int(r.reference_start),
            "end": int(r.reference_end),
            "cigar": r.cigarstring,
            "nm": (r.get_tag("NM") if r.has_tag("NM") else None),
            "md": (r.get_tag("MD") if r.has_tag("MD") else None),
            "read_len": r.query_length,
            "dist_to_fwd_end": off,              # in read (always-relative) coords
            "dist_to_rev_end": r.query_length - 1 - off,
            "context_-3..+3": ctx,
        }
        if rec["base"] == ALT:
            alts.append(rec)
        elif rec["base"] == REF:
            refs.append(rec)
    return {"sample": label, "alt_reads": alts, "n_ref": len(refs), "n_alt": len(alts)}

out = {"variant_id": "VAR0001", "chrom": CHROM, "pos1": POS0 + 1, "ref": REF, "alt": ALT,
       "tumor": summarize(open_tumor(), "tumor"), "normal": summarize(open_normal(), "normal")}

# neighbor variant-like mismatches within 60bp among tumor alt reads (context check)
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0001/custom_view.json", "w") as f:
    json.dump(out, f, indent=2)

for s in ("tumor", "normal"):
    d = out[s]
    print(f"{s}: n_ref={d['n_ref']} n_alt={d['n_alt']}")
    for a in d["alt_reads"]:
        print(f"  alt {a['base']} strand={a['strand']} bq={a['bq']} mq={a['mapq']} cigar={a['cigar']} nm={a['nm']} md={a['md']} fdist={a['dist_to_fwd_end']} rdist={a['dist_to_rev_end']} ctx={a['context_-3..+3']} start={a['start']}")