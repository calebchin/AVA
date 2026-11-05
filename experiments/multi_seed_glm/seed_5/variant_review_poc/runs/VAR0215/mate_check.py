"""Mate-consistency check for VAR0215 chr16:35201211 T>C.
For every read covering the site, report name, strand, base, mate start.
Then pair up: do the mates of alt-C reads also cover the site, and with what base?
"""
import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM = "chr16"
POS0 = 35201211 - 1

f = open_tumor()
site = {}
for col in f.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                    max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
    for pr in col.pileups:
        a = pr.alignment
        base = None
        if pr.query_position is not None and a.query_sequence is not None:
            base = a.query_sequence[pr.query_position].upper()
        site[a.query_name] = dict(base=base, is_rev=a.is_reverse,
                                  mrstart=a.next_reference_start,
                                  start=a.reference_start, mapq=a.mapping_quality,
                                  bq=int(a.query_qualities[pr.query_position])
                                  if pr.query_position is not None and a.query_qualities is not None else None,
                                  tlen=a.template_length, is_proper=a.is_proper_pair)
alt = {k: v for k, v in site.items() if v["base"] == "C"}
fwd_t = {k: v for k, v in site.items() if v["base"] == "T" and not v["is_rev"]}

rows = []
for k, v in sorted(alt.items()):
    mstart, mend = v["mrstart"], None
    # what does the mate show?
    m = None
    for cand, cv in site.items():
        if cv["start"] == v["mrstart"] and cv["is_rev"] != v["is_rev"] and cand != k:
            m = (cand, cv)
    rows.append((k, v, m))

print("alt-C reads (7):")
for k, v, m in rows:
    mateinfo = f"mate {m[0]} base={m[1]['base']} rev={m[1]['is_rev']} mstart={m[1]['start']}" if m else "mate NOT at site"
    print(f"  {k} rev={v['is_rev']} base={v['base']} start={v['start']} mrstart={v['mrstart']} tlen={v['tlen']} proper={v['is_proper']} | {mateinfo}")

# Also: any forward reads whose mate is one of the alt reads
print("\nforward T reads and their mate info (first 40):")
for k, v in list(fwd_t.items())[:40]:
    print(f"  {k} start={v['start']} mrstart={v['mrstart']} tlen={v['tlen']} base={v['base']} bq={v['bq']}")
f.close()

# overlap check: are mates of alt reads expected to overlap the site?
# distance from mate start to site
print("\ndistance from mate start to site (alt reads):")
for k, v in sorted(alt.items()):
    d = POS0 - v["mrstart"]
    print(f"  {k} mrstart={v['mrstart']} site-mrstart={d}")