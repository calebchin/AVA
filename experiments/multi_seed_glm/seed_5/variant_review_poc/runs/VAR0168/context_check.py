"""Custom context check for VAR0168 chr10:78567403 T>C.
Features beyond the shared extractor:
  - base counts +/- 5 bp around the locus in tumor and normal
  - per-read detail at the locus (BQ, MQ, position-in-read, strand)
  - NM and soft-clip on ALL spanning reads (not only alt)
"""
import sys, os, json
from collections import Counter
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS = "chr10", 78567403  # 1-based
POS0 = POS - 1

def pileup(fh, win=5):
    out = {}
    it = fh.pileup(CHROM, POS0 - win, POS0 + win + 1, stepper="nofilter",
                   min_base_quality=0, min_mapping_quality=0, ignore_orphans=False)
    for col in it:
        out[col.reference_pos] = {"depth": col.nsegments, "bases": Counter()}
        for r in (col.pileups() if callable(getattr(col, "pileups", None)) else col.pileups):
            aln = r.alignment
            qpos = r.query_position
            b = (aln.query_sequence[qpos].upper()
                 if (qpos is not None and aln.query_sequence) else "-")
            out[col.reference_pos]["bases"][b] += 1
    return out

res = {}
for name, fh in (("tumor", open_tumor()), ("normal", open_normal())):
    p = pileup(fh)
    ctx = {str(POS0 + d): {"depth": p.get(POS0 + d, {}).get("depth", "?"),
                           "bases": dict(p.get(POS0 + d, {}).get("bases", {}))}
           for d in range(-5, 6)}
    reads = []
    for aln in fh.fetch(CHROM, POS0, POS0 + 1):
        seq = aln.query_sequence
        if seq is None:
            # build from aligned blocks not needed; mark
            seq = ""
        # find query offset of the ref pos
        qoff = None
        for qp, rp in aln.get_aligned_pairs(matches_only=False):
            if rp == POS0:
                qoff = qp
                break
        base = seq[qoff].upper() if (qoff is not None and qoff < len(seq)) else None
        bq = aln.query_qualities[qoff] if (qoff is not None and 0 <= qoff < len(seq)) else None
        reads.append({
            "qname": aln.query_name, "flag": aln.flag,
            "strand": "-" if aln.is_reverse else "+",
            "base": base, "bq": bq, "mapq": aln.mapping_quality,
            "pos_in_read": (qoff + 1) if qoff is not None else None,
            "read_len": len(seq) if seq else None,
            "nm": aln.get_tag("NM") if aln.has_tag("NM") else None,
            "softclip": (aln.query_alignment_end - aln.query_length) if False else
                        (max(0, -(aln.query_alignment_start)) + max(0, aln.query_length - aln.query_alignment_end)
                         if seq else 0),
        })
    res[name] = {"context": ctx, "reads": reads}
    fh.close()

out = {"locus": f"{CHROM}:{POS}", "custom_context": res}
with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "evidence_custom.json"), "w") as f:
    json.dump(out, f, indent=1)

for name in ("tumor", "normal"):
    d = res[name]
    print(f"== {name} ==")
    for k in sorted(d["context"], key=lambda x: int(x)):
        c = d["context"][k]
        print(f"  pos {k}: depth={c['depth']} bases={c['bases']}")
    print("  locus reads:", len(d["reads"]))
    for r in d["reads"][:40]:
        print("   ", json.dumps(r))