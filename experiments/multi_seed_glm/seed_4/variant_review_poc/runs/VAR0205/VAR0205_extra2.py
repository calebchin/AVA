#!/usr/bin/env python
"""Second supplemental pass for VAR0205.

Questions:
  A. How many reads (ref-allele ones included) mismatch at the neighboring site the
     alt reads share (~3 bp away)? If ref reads mismatch there too, the shared
     mismatch is a locus-context property, not an alt-read artifact.
  B. End-distance histogram of ref reads split by strand, and the smallest few
     end_dists among ref reads (to judge whether 'alt clustered at end_dist=2'
     is unusual or the norm at this locus).
  C. MD profiles of ref reads with end_dist<=5 and of low-MQ ref reads.
  D. Whether the 'clean' end_dist=2 MQ60 forward reads' mates also cover the locus.
"""
import json, os, sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr7", 226013, "T", "C"
POS0 = POS1 - 1


def softclip_len(aln):
    if aln.cigartuples is None:
        return 0
    return sum(l for op, l in aln.cigartuples if op == 4)


def profile(bam):
    reads = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            try:
                md = str(aln.get_tag("MD"))
            except KeyError:
                md = None
            reads.append(dict(base=aln.query_sequence[qpos].upper(),
                              bq=iq(aln, qpos),
                              mapq=int(aln.mapping_quality), rev=aln.is_reverse,
                              end_dist=min(qpos, (aln.query_length or len(aln.query_sequence)) - 1 - qpos),
                              ref_start=int(aln.reference_start),
                              softclip=softclip_len(aln), md=md,
                              dup=aln.is_duplicate, sec=aln.is_secondary or aln.is_supplementary))
    return [r for r in reads if not (r["dup"] or r["sec"])]


def iq(aln, qpos):
    return int(aln.query_qualities[qpos]) if aln.query_qualities is not None else None


def main():
    bt = bam_access.open_tumor(); t = profile(bt); bt.close()
    bn = bam_access.open_normal(); n = profile(bn); bn.close()
    for tag, reads in (("TUMOR", t), ("NORMAL", n)):
        ref = [r for r in reads if r["base"] == REF]
        alt = [r for r in reads if r["base"] == ALT]
        # A: MD contains '2C' i.e. mismatch at ref 226015 (2 after variant) OR any second mismatch
        def has_Cneighbor(r):
            return r["md"] is not None and "T2C" in r["md"]
        ref_sharedmm = [r for r in ref if has_Cneighbor(r)]
        alt_sharedmm = [r for r in alt if has_Cneighbor(r)]
        print(f"== {tag} ref={len(ref)} alt={len(alt)}")
        print("A. 'T2C' neighbor-mismatch reads: ref=%d/%d  alt=%d/%d" %
              (len(ref_sharedmm), len(ref), len(alt_sharedmm), len(alt)))
        if ref_sharedmm:
            print("   ref shared-mismatch mapqs:", sorted(r["mapq"] for r in ref_sharedmm)[:20])
        print("   alt shared-mismatch strands:", [("-" if r['rev'] else '+') for r in alt_sharedmm])
        # B
        ed = sorted(r["end_dist"] for r in ref)
        fwd_ed = sorted(r["end_dist"] for r in ref if not r["rev"])
        rev_ed = sorted(r["end_dist"] for r in ref if r["rev"])
        print("B. ref end_dist sorted fwd:", fwd_ed[:12], " rev:", rev_ed[:12])
        print("   ref end_dist<=2:", sum(1 for r in ref if r["end_dist"] <= 2),
              " fwd:", sum(1 for r in ref if r["end_dist"] <= 2 and not r["rev"]),
              " rev:", sum(1 for r in ref if r["end_dist"] <= 2 and r["rev"]))
        print("   alt end_dist fwd:", sorted(r["end_dist"] for r in alt if not r["rev"]),
              " rev:", sorted(r["end_dist"] for r in alt if r["rev"]))
        # C
        near = [r for r in ref if r["end_dist"] <= 5]
        print("C. ref reads end_dist<=5 md:", [(r["md"], r["mapq"], "fwd" if not r["rev"] else "rev") for r in near])


if __name__ == "__main__":
    main()