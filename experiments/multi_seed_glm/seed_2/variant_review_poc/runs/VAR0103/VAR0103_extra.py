#!/usr/bin/env python
"""Extra read-level views for VAR0103 chr4:66898924 G>A (my own addendum, blind).
Only touches the two alignment files via bam_access. No labels, web, or DBs.
Additions vs the shared extractor:
  (a) mate-pair corroboration at the locus (does a read's mate also overlap the site,
      and which base does the mate carry -> true fragment-level double support),
  (b) base composition at the site and neighborhood non-REF mismatch burden,
  (c) read1/read2 identity, strand, NM of alt reads,
  (d) reads whose mate-pair both overlap the site (overlapping-pair check).
"""
import os, sys, json
from collections import Counter
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access  # noqa: E402

CHROM, POS1, REF, ALT = "chr4", 66898924, "G", "A"
POS0 = POS1 - 1
WIN = 50

def qpos_at(aln, ref_pos0):
    """Query offset aligned to a reference position, else None (not covered / deletion).
    get_aligned_pairs() yields (query_position, reference_position)."""
    for qq, rq in aln.get_aligned_pairs():
        if rq == ref_pos0:
            return qq
    return None

def main():
    out = {}
    for label in ("tumor", "normal"):
        bam1 = bam_access.open_tumor() if label == "tumor" else bam_access.open_normal()
        site = []      # reads overlapping the site
        window = []    # reads overlapping +-50 window
        for aln in bam1.fetch(CHROM, POS0 - WIN, POS0 + WIN):
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            seq = aln.query_sequence
            if seq is None or aln.query_qualities is None or aln.cigartuples is None:
                continue
            window.append(aln)
            if aln.reference_start <= POS0 < (aln.reference_end or -1):
                qpos = qpos_at(aln, POS0)
                if qpos is not None and qpos >= 0:
                    site.append(dict(
                        aln=aln, name=aln.query_name, base=seq[qpos].upper(),
                        is_rev=aln.is_reverse, r1=aln.is_read1,
                        mq=aln.mapping_quality, ref_start=int(aln.reference_start),
                        nm=aln.get_tag("NM") if aln.has_tag("NM") else None,
                    ))
        ref_r = [r for r in site if r["base"] == REF]
        alt_r = [r for r in site if r["base"] == ALT]
        # neighborhood burden: per read, mismatches vs site-base majority in 0..WIN-1 around
        burden = []
        for r in site:
            aln = r["aln"]
            pairs = aln.get_aligned_pairs()
            near = 0
            for qq, rq in pairs:
                if rq is not None and qq is not None and abs(rq - POS0) <= WIN:
                    if aln.query_sequence[qq].upper() != REF:
                        near += 1
            burden.append(dict(name=r["name"], base=r["base"], non_ref_in_win=near,
                               dist_from_read_end=None))
        # name multiplicity at the site (overlapping mates both counted)
        cnt = Counter(r["name"] for r in site)
        twice = {n: c for n, c in cnt.items() if c > 1}
        out[label] = dict(
            site_depth=len(site),
            composition=dict(Counter(r["base"] for r in site)),
            alt_rows=[dict(name=r["name"], strand=("rev" if r["is_rev"] else "fwd"),
                           r1=r["r1"], mq=r["mq"], ref_start=r["ref_start"], nm=r["nm"])
                      for r in alt_r],
            burden=burden,
            names_twice=twice,
        )
        # for each alt read find its mate by name and see if it overlaps the site
        mates = []
        names = {r["name"] for r in alt_r}
        for aln in bam1.fetch(CHROM, POS0 - 1, POS0 + 1):
            if aln.query_name in names:
                qpos = qpos_at(aln, POS0)
                b = None
                if qpos is not None and qpos >= 0 and aln.query_sequence:
                    b = aln.query_sequence[qpos].upper()
                mates.append(dict(name=aln.query_name, is_read1=aln.is_read1,
                                  is_rev=aln.is_reverse, base=b,
                                  mq=aln.mapping_quality))
        out[label]["alt_read_overlapping_mates"] = mates
    path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "evidence_extra.json")
    with open(path, "w") as fh:
        json.dump(out, fh, indent=2, default=str)
    for label in ("tumor", "normal"):
        d = out[label]
        print(f"== {label} depth={d['site_depth']} comp={d['composition']}")
        print("  alt_rows:", json.dumps(d["alt_rows"]))
        print("  mates:", json.dumps(d["alt_read_overlapping_mates"]))
        import collections
        hist = collections.Counter(b["non_ref_in_win"] for b in d["burden"])
        print("  non-ref-in-window hist:", dict(sorted(hist.items())))

if __name__ == "__main__":
    main()