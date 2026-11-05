#!/usr/bin/env python
"""Second-pass check for VAR0074 (iterates pileup columns in one pass): per alt
read, where do its extra mismatches sit in the window (clustered near the site =
misalignment/cross-map, vs absent = clean)? Ref reads give background."""
import json, sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr1", 13378066, "C", "T"
POS0 = POS1 - 1
W = 60

bam = bam_access.open_tumor()
per_read_cols = collections.defaultdict(dict)   # id(aln) -> dict(read info + [(rp,qpos)])
cons = collections.defaultdict(collections.Counter)
for pcol in bam.pileup(CHROM, POS0 - W, POS0 + W + 1, stepper="nofilter",
                       max_depth=1_000_000, min_base_quality=0):
    rp = pcol.reference_pos
    if rp > POS0 + W:
        continue
    for pr in pcol.pileups:
        a = pr.alignment
        if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
            continue
        q = pr.query_position
        if q is None:
            continue
        b = a.query_sequence[q].upper()
        bq = a.query_qualities[q] if a.query_qualities is not None else None
        if a.mapping_quality >= 40 and bq is not None and bq >= 25:
            cons[rp][b] += 1
        e = per_read_cols[(a.query_name, int(a.is_read1), int(a.is_reverse))]
        if not e:
            e.update(name=a.query_name, strand=("-" if a.is_reverse else "+"),
                     mapq=int(a.mapping_quality),
                     nm=int(a.get_tag("NM")) if a.has_tag("NM") else None,
                     dist_start=POS0 - a.reference_start,
                     qlen=a.query_length or len(a.query_sequence),
                     cols=[])
        e["cols"].append((rp, q, b, bq))
bam.close()
consensus = {rp: c.most_common(1)[0][0] for rp, c in cons.items()}

rows = []
for e in per_read_cols.values():
    if not e["cols"]:
        continue
    at_site = None
    mm = []
    for rp, q, b, bq in e["cols"]:
        if rp == POS0 and q is not None:
            at_site = b
        cb = consensus.get(rp)
        if cb is not None and b != cb:
            mm.append(dict(rel=rp - POS0, base=b, refb=cb, bq=bq,
                           dist_to_read_end=min(q, e["qlen"] - 1 - q)))
    rows.append(dict(name=e["name"], at_site=at_site, strand=e["strand"],
                     mapq=e["mapq"], nm=e["nm"], dist_start=e["dist_start"],
                     mm_count=len(mm), mismatches=mm))

alts = [r for r in rows if r["at_site"] == ALT]
refs = [r for r in rows if r["at_site"] == REF and r["mapq"] >= 40]

def summ(rs, tag):
    counts = collections.Counter(r["mm_count"] for r in rs)
    tot, near, tot_all = 0, 0, 0
    for r in rs:
        tot += r["mm_count"]
        for m in r["mismatches"]:
            if abs(m["rel"]) <= 5 and m["rel"] != 0:
                near += 1
    print(f"{tag}: n={len(rs)} mm_hist={dict(sorted(counts.items()))} tot_nonref_mm={tot} mm_within_5bp_site={near}")
    return dict(n=len(rs), hist=dict(sorted(counts.items())), tot_nonref_mm=tot,
                mm_within_5bp_site=near)

sa = summ(alts, "ALT reads (all primary, T at site)")
sr = summ(refs, "REF reads (MQ>=40)")

print("\nALT reads: mismatch detail (rel offset from site, base>consensus, baseQ, dist to read end)")
for r in sorted(alts, key=lambda x: -x["mapq"]):
    mm = ["%+d %s>%s bq%d end%d" % (m["rel"], m["refb"], m["base"], m["bq"], m["dist_to_read_end"])
          for m in r["mismatches"]]
    print("  %s MQ=%-3d NM=%s distStart=%-4d : %s" %
          (r["name"][:26], r["mapq"], r["nm"], r["dist_start"],
           "; ".join(mm) if mm else "NO other mismatches in window"))

print("\nMQ strata (window coverage):")
for lo, hi in [(0, 19), (20, 29), (30, 39), (40, 60)]:
    na = sum(1 for r in alts if lo <= r["mapq"] <= hi)
    nr = sum(1 for r in refs if lo <= r["mapq"] <= hi)
    print(f"  MQ {lo:2d}-{hi:2d}: alt={na} ref(MQ>=40 set)={nr}")

json.dump(dict(alt_summary=sa, ref_summary=sr,
               window=60, site=dict(chrom=CHROM, pos=POS1, ref=REF, alt=ALT),
               alt_rows=alts),
          open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0074/window_check.json", "w"), indent=2)