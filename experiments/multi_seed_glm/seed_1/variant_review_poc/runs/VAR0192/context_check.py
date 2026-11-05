"""VAR0192 custom context features:
- per-column base composition across a +/-60bp window (tumor/normal); the modal base
  approximates the reference, extra bases flag misalignment/neighbor artifacts.
- NM/CIGAR/MQ of reads spanning the locus.
"""
import sys, os, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS = "chr2", 115833229  # 1-based
WIN = 60

def scan(handle):
    start = POS - 1 - WIN
    end = POS - 1 + WIN
    cols = {}
    for col in handle.pileup(CHROM, start, end, stepper="nofilter", min_baseq=0,
                             truncate=False):
        if not (start <= col.reference_pos < end):
            continue
        bases = collections.Counter()
        for r in col.pileups:
            if r.is_del or r.is_refskip or r.query_position is None:
                continue
            bases[r.alignment.query_sequence[r.query_position].upper()] += 1
        cols[col.reference_pos] = dict(bases)
    return cols

out = {"tumor": {}, "normal": {}}
for name, opener in (("tumor", open_tumor), ("normal", open_normal)):
    aln = opener()
    cols = scan(aln)
    anom = {}
    for p, bases in sorted(cols.items()):
        if not bases:
            continue
        modal, n_modal = max(bases.items(), key=lambda kv: kv[1])
        depth = sum(bases.values())
        other = {b: c for b, c in bases.items() if b != modal and c >= 2}
        # report columns where >=2 reads disagree with the modal base (candidate neighbor artifacts)
        if other and depth >= 10 and p != POS - 1:
            frac = sum(other.values()) / depth
            if frac >= 0.05:
                anom[str(p + 1)] = {"depth": depth, "bases": bases}
    nms = []
    for r in aln.fetch(CHROM, POS - 1, POS):
        if r.is_unmapped or r.is_secondary or r.is_supplementary:
            continue
        nms.append({"name": r.query_name, "alen": r.query_alignment_length,
                    "NM": r.get_tag("NM") if r.has_tag("NM") else None,
                    "cigar": r.cigarstring, "MQ": r.mapping_quality,
                    "start": r.reference_start})
    out[name] = {
        "window_col_nonmodal_sites": anom,
        "locus_bases": cols.get(POS - 1, {}),
        "n_reads_spanning_locus": len(nms),
        "nm_dist": dict(collections.Counter(x["NM"] for x in nms)),
    }
    aln.close()

with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "context_check.json"), "w") as f:
    json.dump(out, f, indent=2)
print(json.dumps(out, indent=2))