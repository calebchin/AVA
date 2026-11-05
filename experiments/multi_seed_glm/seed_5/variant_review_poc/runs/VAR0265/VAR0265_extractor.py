#!/usr/bin/env python3
"""Custom follow-up checks for VAR0265 (chr13:84723629 T>C).

Derived view on top of scripts/extract_pileup_features.py, computed directly via
bam_access. Adds:
  - alt read mate/fragment identity (are same-start reads the same fragment?)
  - read1/read2 balance of alt reads
  - NM distribution of ref reads vs alt reads (local misalignment context)
  - strand-consistency of mate positions
"""
import sys, json
from collections import Counter

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal  # noqa: E402

CHROM, POS, REF, ALT = "chr13", 84723629, "T", "C"
ZERO = POS - 1

out = {"variant_id": "VAR0265", "chrom": CHROM, "pos": POS, "custom_checks": {}}

def collect(bam):
    """One read per template at the locus: keep the read whose base we query."""
    base_of = {}         # qname -> base
    reads_of = {}        # qname -> record
    for r in bam.fetch(CHROM, ZERO, POS):
        if r.is_unmapped or r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_qcfail:
            continue
        for qpos, rpos in r.get_aligned_pairs(matches_only=True):
            if rpos == ZERO:
                base_of[r.query_name] = r.query_sequence[qpos]
                reads_of[r.query_name] = r
                break
    return base_of, reads_of

for name, opener in (("tumor", open_tumor), ("normal", open_normal)):
    bam = opener()
    base_of, reads_of = collect(bam)
    alt = [q for q, b in base_of.items() if b.upper() == ALT]
    ref = [q for q, b in base_of.items() if b.upper() == REF]

    detail, r1 = [], 0
    read2_ct = 0
    nm_alt, nm_ref = Counter(), Counter()
    starts = Counter()
    for q in alt:
        r = reads_of[q]
        tag = "r1" if r.is_read1 else ("r2" if r.is_read2 else "?")
        r1 += tag == "r1"
        read2_ct += tag == "r2"
        starts[r.reference_start] += 1
        detail.append({"qname": q, "strand": "-" if r.is_reverse else "+",
                       "start": r.reference_start, "mate_start": r.next_reference_start,
                       "read": tag, "mapq": r.mapping_quality,
                       "nm": r.get_tag("NM") if r.has_tag("NM") else None})
        if r.has_tag("NM"):
            nm_alt[r.get_tag("NM")] += 1
    for q in ref:
        r = reads_of[q]
        if r.has_tag("NM"):
            nm_ref[r.get_tag("NM")] += 1

    # same template appearing twice at the site (both mates) would share a qname
    # -> count distinct qnames vs count of alt observations
    # fragment identity: two reads with same start & opposite strand may be one
    # template if each is the other's mate (mate_start == other's start)
    frag_keys = set()
    for d in detail:
        frag_keys.add((min(d["start"], d["mate_start"]),
                       "r1" if d["read"] == "r1" else "r2" if d["read"] == "r2" else d["qname"]))
    # better template key: r1 and r2 of same template typically share qname in BAMs
    # except read1/read2 suffix; collapse pairs with identical (start-range) too

    out["custom_checks"][name] = {
        "depth_seen": len(base_of),
        "alt_reads": len(alt),
        "ref_reads": len(ref),
        "alt_read1": r1,
        "alt_read2": read2_ct,
        "alt_distinct_qnames": len(set(alt)),
        "alt_start_positions": sorted(starts.items()),
        "alt_frag_keys": len(frag_keys),
        "alt_read_detail": detail,
        "alt_nm_dist": dict(nm_alt),
        "ref_nm_dist": dict(nm_ref),
    }
    bam.close()

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0265/evidence.json") as f:
    base = json.load(f)
base["custom_checks"] = out["custom_checks"]
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0265/evidence.json", "w") as f:
    json.dump(base, f, indent=2)
print(json.dumps(out["custom_checks"], indent=2))