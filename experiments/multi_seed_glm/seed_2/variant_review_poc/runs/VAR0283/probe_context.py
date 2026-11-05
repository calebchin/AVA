#!/usr/bin/env python
"""Custom probe for VAR0283 chr19:42482665 C>T (derived from shared extractor).
Adds: +/-5bp neighborhood mismatch context per read, read lengths/fragment info,
per-read sequence around the site, and neighborhood base composition in tumor/normal.
"""
import os, sys, json
import pysam

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr19", 42482665, "C", "T"
POS0 = POS1 - 1
FLANK = 5  # neighborhood window: POS0-FLANK .. POS0+FLANK

def probe(bam, label):
    out = {"sample": label, "reads": []}
    for col in bam.pileup(CHROM, POS0 - FLANK, POS0 + FLANK + 1, truncate=False,
                          stepper="nofilter", max_depth=1_000_000,
                          min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                out["reads"].append({"name": aln.query_name, "note": "deletion/skip at site"})
                continue
            seq = aln.query_sequence
            quals = [int(q) for q in aln.query_qualities] if aln.query_qualities is not None else []
            qlen = aln.query_length or len(seq)
            # gather neighborhood bases (relative offsets -5..+5)
            nb = {}
            for off in range(-FLANK, FLANK + 1):
                p = POS0 + off
                q = qpos + off
                if 0 <= q < qlen:
                    nb[off] = seq[q].upper()
            # count mismatches vs ref base across the window (approx; ignores indels/MD)
            win = {"name": aln.query_name,
                   "base_at_site": seq[qpos].upper(),
                   "bq_at_site": int(quals[qpos]) if quals else None,
                   "mapq": int(aln.mapping_quality),
                   "is_rev": bool(aln.is_reverse),
                   "is_dup": bool(aln.is_duplicate),
                   "read_len": qlen,
                   "qpos_at_site": qpos,
                   "end_dist": min(qpos, qlen - 1 - qpos),
                   "start_pos": int(aln.reference_start),
                   "mate_start": (int(aln.next_reference_start) if aln.next_reference_start is not None else None),
                   "neighborhood": nb,
                   "window_mismatches_vs_refC": sum(1 for off, b in nb.items() if off != 0 and b != REF),
                   "softclip": sum(l for op, l in (aln.cigartuples or []) if op == 4),
                   }
            out["reads"].append(win)
    return out

def main():
    res = {"variant": f"{CHROM}:{POS1}{REF}>{ALT}", "tumor": probe(bam_access.open_tumor(), "tumor"),
           "normal": probe(bam_access.open_normal(), "normal")}
    with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0283/probe_context.json", "w") as f:
        json.dump(res, f, indent=2)
    # compact print: alt reads detail + window mismatch stats
    for lab in ("tumor", "normal"):
        alt = [r for r in res[lab]["reads"] if r.get("base_at_site") == ALT]
        print(f"--- {lab}: {len(res[lab]['reads'])} reads, {len(alt)} alt reads")
        for r in alt:
            print(json.dumps(r))
        # count of reads with window mismatches among non-alt reads
        others = [r for r in res[lab]["reads"] if r.get("base_at_site") and r.get("base_at_site") != ALT]
        mm = [r["window_mismatches_vs_refC"] for r in others]
        print(f"    non-alt reads ({len(others)}): window(+-5bp) mismatches-vs-refC counts: {sorted(set(mm))} mean={sum(mm)/max(1,len(mm)):.2f}")
        # neighbor mismatch types breakdown
        from collections import Counter
        c = Counter()
        for r in others:
            for off, b in r.get("neighborhood", {}).items():
                if off != 0 and b != REF:
                    c[(off, b)] += 1
        print(f"    neighbor mismatch breakdown (offset,base)->count: {dict(c)}")

if __name__ == "__main__":
    main()