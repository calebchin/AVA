#!/usr/bin/env python
"""Subpopulation characterization for VAR0100.
- All tumor site reads: qlen, flag, TLEN, mate coords, base at site, ref_start/end.
- Mates of the 4 G reads and of the 2 A-reads-ending-4764299: are they proper
  fragments? lengths? Do mates cover any nearby site?
- Normal site reads: qlen distribution and the 4764299-enders' lengths.
"""
import sys, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr16", 4764292, "A", "G"
POS0 = POS1 - 1


def site_reads(bam):
    seen = {}
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            a = pr.alignment
            key = (a.query_name, a.reference_start, a.flag)
            if key in seen or a.is_secondary or a.is_supplementary or a.is_duplicate:
                continue
            seen[key] = pr
    return seen


def fetch_by_name(bam, name):
    return [a for a in bam.fetch(CHROM, 4700000, 4830000) if a.query_name == name]


def main():
    out = {}
    bt = bam_access.open_tumor()
    rows = []
    for key, pr in site_reads(bt).items():
        a, q = pr.alignment, pr.query_position
        b = a.query_sequence[q].upper()
        bq = int(a.query_qualities[q])
        rows.append(dict(name=a.query_name, base=b, bq=bq, mapq=int(a.mapping_quality),
                         strand=("-" if a.is_reverse else "+"), flag=a.flag,
                         start=int(a.reference_start), end=int(a.reference_end),
                         qlen=a.query_length, tlen=a.template_length,
                         mate_start=int(a.next_reference_start)))
    out["tumor_site_reads"] = sorted(rows, key=lambda r: (r["base"], r["end"]))
    names_g = ["K00139:315:HKKFGBBXX:7:1120:29450:26737",
               "K00139:315:HKKFGBBXX:3:1217:20863:28003",
               "K00139:315:HKKFGBBXX:7:1104:15088:35440",
               "K00139:315:HKKFGBBXX:1:1211:25735:18721"]
    names_a = ["K00139:315:HKKFGBBXX:3:2222:26364:13236",
               "K00139:315:HKKFGBBXX:7:1114:11302:31238"]
    mates = {}
    try:
        for n in names_g + names_a:
            recs = [x for x in bt.fetch(CHROM, 4750000, 4775000) if x.query_name == n]
            mates[n] = [dict(flag=x.flag, strand=("-" if x.is_reverse else "+"),
                             start=int(x.reference_start), end=int(x.reference_end),
                             qlen=x.query_length, mapq=int(x.mapping_quality),
                             cigar=x.cigarstring, tlen=x.template_length) for x in recs]
    except Exception as e:
        mates["error"] = str(e)
    out["mates"] = mates
    bt.close()

    bn = bam_access.open_normal()
    nrs = []
    for key, pr in site_reads(bn).items():
        a, q = pr.alignment, pr.query_position
        b = a.query_sequence[q].upper()
        nrs.append(dict(name=a.query_name, base=b, bq=int(a.query_qualities[q]),
                        strand=("-" if a.is_reverse else "+"), flag=a.flag,
                        start=int(a.reference_start), end=int(a.reference_end),
                        qlen=a.query_length, tlen=a.template_length))
    out["normal_site_reads"] = sorted(nrs, key=lambda r: r["end"])
    bn.close()

    with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0100/subpop_check.json", "w") as fh:
        json.dump(out, fh, indent=2)
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()