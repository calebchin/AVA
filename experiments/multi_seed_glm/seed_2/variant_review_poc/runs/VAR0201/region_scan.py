#!/usr/bin/env python
"""VAR0201 neighborhood scan (custom extractor copy, view G):
For every position within +/-300bp of the site: count reads, per-base strand counts,
mean MQ of non-consensus reads, and fragment distinctness. Purpose: does the region
show OTHER one-stranded low-MQ minor alleles (regional artifact signature), or is
this locus unique in character?
Also (view H): insert-size / read-length distribution of ref vs alt fragments at site.
"""
import json, sys, statistics as st
from collections import Counter, defaultdict
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CHROM = "chr7"; POS0 = 150163310; REF, ALT = "C", "T"
SPAN = 300

def main():
    report = {}
    for sname, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
        bam = opener()
        # read cache over window
        per_pos = defaultdict(lambda: defaultdict(list))  # refpos -> base -> list of dict
        frag_at_pos = defaultdict(lambda: defaultdict(set))  # refpos -> base -> frag names
        for aln in bam.fetch(CHROM, POS0 - SPAN, POS0 + SPAN + 1):
            if aln.is_secondary or aln.is_supplementary or aln.is_unmapped: continue
            nm = int(aln.get_tag("NM")) if aln.has_tag("NM") else None
            for qpos, refpos in aln.get_aligned_pairs(matches_only=True):
                if not (POS0 - SPAN <= refpos <= POS0 + SPAN): continue
                base = aln.query_sequence[qpos].upper()
                bq = int(aln.query_qualities[qpos]) if aln.query_qualities is not None else None
                per_pos[refpos][base].append(dict(rev=bool(aln.is_reverse), mq=int(aln.mapping_quality),
                                                  bq=bq, frag=aln.query_name, nm=nm))
                frag_at_pos[refpos][base].add(aln.query_name)
        # read length distribution (primary reads overlapping site only)
        rlens = []
        isize_ref, isize_alt = [], []
        for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                              max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
            for pr in col.pileups:
                aln = pr.alignment
                if aln.is_secondary or aln.is_supplementary or aln.is_unmapped: continue
                rlens.append(aln.query_length)
        rec = dict(read_lengths=dict(Counter(rlens).most_common(12)),
                   n_read_entries=len(rlens))
        # per-position minor allele summary
        rows = []
        for refpos in range(POS0 - SPAN, POS0 + SPAN + 1):
            bybase = per_pos.get(refpos)
            if not bybase: continue
            tot = sum(len(v) for v in bybase.values())
            cbase, cvals = max(bybase.items(), key=lambda kv: len(kv[1]))
            others = {b: v for b, v in bybase.items() if b != cbase}
            if not others: continue
            for b, v in others.items():
                mf = sum(1 for r in v if r["rev"]); nr = len(v) - mf
                mq = st.mean([r["mq"] for r in v])
                rows.append(dict(offset=refpos - POS0, base=b, n=len(v), fwd=mf, rev=nr,
                                 mq=round(mq, 1), bq_med=st.median([r["bq"] for r in v if r["bq"]]),
                                 n_frags=len(frag_at_pos[refpos][b])))
        rec["minor_allele_rows"] = rows
        report[sname] = rec
        bam.close()

    with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0201/region_scan.json", "w") as fh:
        json.dump(report, fh, indent=2, default=str)

    for s, r in report.items():
        print(f"== {s} == read length dist: {r['read_lengths']} (entries {r['n_read_entries']})")
        print(f" minor (non-consensus) rows in +/-{SPAN}:")
        for row in r["minor_allele_rows"]:
            f = row["offset"] >= 0 and row["offset"] or row["offset"]
            flag = " <<< SITE" if row["offset"] == 0 else ""
            print(f"  {row['offset']:+5d} base={row['base']} n={row['n']:3d} fwd={row['fwd']:3d} rev={row['rev']:3d} "
                  f"mq={row['mq']} bqmed={row['bq_med']} frags={row['n_frags']}{flag}")

if __name__ == "__main__":
    main()