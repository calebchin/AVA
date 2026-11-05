#!/usr/bin/env python
"""Authoritative per-read verification: for every read spanning the site, compute the
reference position via cigar, take the raw base, complement if reverse. Also count
bases by strand at the site and at neighbor 17903631. Also fragment-level grouping
of alt reads by full fragment identity (query_name + mate coords)."""
import sys
from collections import Counter
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
import bam_access

COMP = str.maketrans("ACGTacgtN", "TGCAtgcaN")

def analyze(opener, label, sites):
    bam = opener()
    print("=" * 20, label, "=" * 20)
    res = {s: Counter() for s in sites}
    frag = {"alt_start": set(), "alt_mates": [], "alt_names": []}
    for col in bam.pileup("chr17", min(sites) - 1, max(sites), truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        for pr in col.pileups:
            aln = pr.alignment
            if pr.query_position is None:
                continue
            # authoritative ref position of query_position: walk the cigar aligned block
            ref_pos_at_q = aln.get_reference_positions(full_length=True)[pr.query_position]
            raw = aln.query_sequence[pr.query_position].upper()
            base = raw if not aln.is_reverse else raw.translate(COMP)
            if ref_pos_at_q + 1 in res:
                res[ref_pos_at_q + 1][base] += 1
                if aln.reference_start <= 17903637 <= aln.reference_end:
                    pass
            if ref_pos_at_q + 1 == 17903638 and base == "G":
                frag["alt_start"].add(aln.reference_start)
                frag["alt_names"].append((aln.query_name, aln.is_reverse, aln.is_read2,
                                          aln.next_reference_start))
    for s in sorted(res):
        tot = sum(res[s].values())
        print(f"  site {s}: fwd-orient bases {dict(res[s])} (n={tot})")
    print("  alt fragment starts:", sorted(frag["alt_start"]))
    for nm, rev, r2, mate in frag["alt_names"]:
        print(f"    alt read {nm[:10]}… rev={rev} read2={r2} mate_start={mate}")
    bam.close()

analyze(bam_access.open_tumor, "tumor", (17903631, 17903632, 17903638))
analyze(bam_access.open_normal, "normal", (17903631, 17903632, 17903638))
