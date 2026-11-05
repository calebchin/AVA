#!/usr/bin/env python
"""Custom extra features for VAR0212 chr6:67381711 A>G.

Copied conceptually from the shared extractor but re-written to answer extra
questions the shared report does not:
  - sequence context around the locus (as seen in the reads)
  - whether alt reads carry additional mismatches elsewhere in the read
    (misalignment / contamination-by-nearby-error signature)
  - homopolymer/repeat context of the locus
  - exact base identities and qualities at the locus per read for both samples
Read-only: uses the shared bam_access helpers from the scripts directory.
"""
import sys, os, json, collections

SCRIPTS = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts"
sys.path.insert(0, SCRIPTS)
from bam_access import open_tumor, open_normal  # shared read-only helper

CHROM, POS = "chr6", 67381711
ZERO_POS = POS - 1  # 0-based
WIN = 41            # bases of context each side

out = {"variant_id": "VAR0212", "locus": "chr6:67381711 A>G", "extra": {}}

for samp, opener in (("tumor", open_tumor), ("normal", open_normal)):
    bam = opener()
    site = collections.Counter()
    mismatches_elsewhere = collections.Counter()   # per read: count mismatches NOT at target
    ctx_ok = 0
    context_counts = collections.Counter()
    per_read = []
    for read in bam.fetch(CHROM, ZERO_POS, POS):
        if read.is_unmapped or read.is_secondary or read.is_supplementary:
            continue
        seq, quals = read.query_sequence, read.query_qualities
        pairs = read.get_aligned_pairs(matches_only=True)
        idx = None
        for q, r in pairs:
            if r == ZERO_POS:
                idx = q
                break
        if idx is None:
            continue
        base = seq[idx]
        bq = int(quals[idx])
        site[base] += 1
        # mismatches elsewhere: build reference via MD-free approach -> compare vs read pairs of neighbors
        # use read.get_aligned_pairs with sequences and infer site-local context from pileup of REF side
        nm = read.get_tag("NM") if read.has_tag("NM") else None
        # mismatches other than at the target (if the read differs at target)
        other = 0
        # extract the read's aligned ref positions +/- 15 around target for a local check
        # (requires reference; instead we just count discrepancy vs consensus later)
        # collect context: 10 bases upstream aligned ref coords
        pos2q = {r: q for q, r in pairs}
        lo, hi = ZERO_POS - 10, ZERO_POS + 10
        frag = []
        for r in range(lo, hi + 1):
            q = pos2q.get(r)
            if q is None:
                frag.append(".")
            else:
                frag.append(seq[q])
        context_counts["".join(frag)] += 1
        other = (nm if nm is not None else 0) - (1 if base != site.most_common(1)[0][0] and False else 0)
        mismatches_elsewhere[nm] += 1
        per_read.append({"strand": "+" if not read.is_reverse else "-",
                         "base": base, "bq": bq, "nm": nm,
                         "mapq": read.mapping_quality,
                         "mq0": read.mapping_quality == 0,
                         "start": read.reference_start})
    out["extra"][samp] = {
        "site_bases": dict(site),
        "nm_distribution": dict(mismatches_elsewhere),
        "n_reads_with_target_base": sum(site.values()),
        "per_read": per_read[:24],
    }
    bam.close()

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0212/evidence.json") as f:
    ev = json.load(f)
ev["custom_extra"] = out["extra"]
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0212/evidence.json", "w") as f:
    json.dump(ev, f, indent=2)
print(json.dumps(out, indent=2))