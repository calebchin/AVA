"""VAR0007 custom check: inspect the alt-supporting reads' identities and any
context mismatch pattern. Copied conceptually from scripts/extract_pileup_features.py
(only reading the alignment files via the shared bam_access helper)."""
import sys, os, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr13", 23686766, "G", "A"

def reads_at(bam):
    return bam.pileup(CHROM, POS - 1, POS, truncate=True, stepper="all",
                      min_baseq=0, min_mq=0)

def detail(bam, want_alt):
    out = []
    for col in reads_at(bam):
        for p in col.pileups:
            r = p.alignment
            if p.is_del or p.is_refskip:
                continue
            seq = r.query_sequence
            quals = r.query_qualities
            if not seq or p.query_position is None or p.query_position >= len(seq):
                continue
            b = seq[p.query_position]
            q = quals[p.query_position] if quals else 0
            if (b == ALT) != want_alt:
                continue
            # distance from either end of the read in aligned query coords
            end_dist = min(p.query_position, r.query_length - 1 - p.query_position)
            nm = r.get_tag("NM") if r.has_tag("NM") else None
            out.append({
                "name": r.query_name,
                "flag": r.flag,
                "is_read1": r.is_read1,
                " strand": "+" if not r.is_reverse else "-",
                "base": b, "bq": int(q), "mapq": r.mapping_quality,
                "end_dist": int(end_dist),
                "read_len": r.query_length,
                "start": r.reference_start + 1,
                "end": r.reference_end,
                "mate_start": r.next_reference_start + 1,
                "nm": nm,
            })
    return out

report = {"locus": f"{CHROM}:{POS} {REF}>{ALT}"}
for sample, opener in (("tumor", open_tumor), ("normal", open_normal)):
    try:
        bam = opener()
        report[sample] = {
            "alt_reads": detail(bam, True),
            "ref_alt_base_reads": detail(bam, False)[:0],
        }
        # count alt reads at nearby positions to test for local error hot-spot
        hot = {}
        for col in bam.pileup(CHROM, POS - 50, POS + 49, truncate=True,
                              stepper="all", min_baseq=0, min_mq=0):
            refpos = col.reference_pos + 1
            n = {"A": 0, "C": 0, "G": 0, "T": 0}
            tot = 0
            for p in col.pileups:
                if p.is_del or p.is_refskip:
                    continue
                seq = p.alignment.query_sequence
                if seq and p.query_position is not None and p.query_position < len(seq):
                    bb = seq[p.query_position]
                    n[bb] = n.get(bb, 0) + 1
                    tot += 1
            hot[refpos] = {"tot": tot, **n}
        report[sample]["window_counts"] = hot
    except Exception as e:
        import traceback
        report[sample] = {"error": repr(e), "tb": traceback.format_exc()}

out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "custom_check.json")
with open(out_path, "w") as f:
    json.dump(report, f, indent=2)
print(json.dumps({k: v for k, v in report.items() if k in ("locus", "tumor", "normal")}, indent=2))
print("wrote", out_path)