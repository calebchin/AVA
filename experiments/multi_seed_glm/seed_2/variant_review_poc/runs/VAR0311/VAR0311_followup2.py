"""VAR0311: proper alt-read identification (base G exactly at offset 0) + consensus-mismatch
profiling for tumor and normal, with a matched background of ref reads."""
import sys, json, collections, statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CHROM, POS0, REF, ALT = "chr7", 57956026, "A", "G"
RANGE_SPAN = 60  # offsets collected: >= -60 and <= +60 relative to POS0

out = {}
for sample, openf in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = openf()
    readbases = collections.defaultdict(dict)
    readmeta = {}
    for col in bam.pileup(CHROM, POS0 - RANGE_SPAN, POS0 + RANGE_SPAN + 1, stepper="nofilter",
                          max_depth=100000, min_base_quality=0, ignore_overlaps=False):
        off = col.reference_pos - POS0
        if not (-RANGE_SPAN <= off <= RANGE_SPAN):
            continue
        for pr in col.pileups:
            a = pr.alignment
            if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
                continue
            if pr.query_position is None or a.query_sequence is None:
                continue
            b = a.query_sequence[pr.query_position].upper()
            bq = int(a.query_qualities[pr.query_position]) if a.query_qualities is not None else 0
            if b not in "ACGT" or bq < 25:
                continue
            readbases[(sample, a.query_name)][off] = b
            readmeta[(sample, a.query_name)] = dict(is_rev=a.is_reverse, start=int(a.reference_start))
    bam.close()

    # consensus per offset from all collected reads (BQ>=25 already filtered)
    cons = {}
    for off in range(-RANGE_SPAN, RANGE_SPAN + 1):
        c = collections.Counter(d[off] for d in readbases.values() if off in d)
        if c and c.most_common(1)[0][1] >= 5:
            cons[off] = c.most_common(1)[0][0]

    alt_reads = [k for k, d in readbases.items() if d.get(0) == ALT]
    ref_reads = [k for k, d in readbases.items() if d.get(0) == REF]

    def mm(key):
        d = readbases[key]
        return dict(count=sum(1 for off, b in d.items() if cons.get(off) != b and(off, b) in d.items() and off not in ()),
                    offsets=sorted(off for off, b in d.items() if cons.get(off) != b),
                    covered=len(d))
    def m2(key):
        d = readbases[key]
        offs = sorted(off for off, b in d.items() if cons.get(off) != b)
        return dict(count=len(offs), offsets=offs, covered=len(d))

    alt_mm = {k[1].split(":")[-1] + "/start" + str(readmeta[k]["start"]) / 1 if False else k[1]: m2(k) for k in alt_reads}
    ref_mm_counts = [m2(k)["count"] for k in ref_reads]
    ref_mm = dict(n=len(ref_mm_counts), mean=round(st.mean(ref_mm_counts), 3),
                  median=st.median(ref_mm_counts), max=max(ref_mm_counts),
                  frac_zero=round(sum(1 for v in ref_mm_counts if v == 0) / len(ref_mm_counts), 3),
                  nonzero_offsets=collections.Counter(
                      off for k in ref_reads for off, b in readbases[k].items()
                      if cons.get(off) != b))

    # offset histogram of alt-read non-locus mismatches
    alt_extra = collections.Counter()
    for k in alt_reads:
        for off in m2(k)["offsets"]:
            if off != 0:
                alt_extra[off] += 1

    out[sample] = dict(
        n_consensus_positions=len(cons),
        alt_reads=[dict(name=k[1], strand="-" if readmeta[k]["is_rev"] else "+",
                        start=readmeta[k]["start"], **m2(k)) for k in alt_reads],
        ref_mm_background=ref_mm,
        alt_extra_mm_offsets=dict(alt_extra),
        alt_name_list=sorted(k[1] for k in alt_reads),
    )

ev_path = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0311/evidence.json"
with open(ev_path) as f:
    ev = json.load(f)
ev["extra"]["alt_vs_consensus"] = {
    "tumor": out["tumor"], "normal": out["normal"],
}
with open(ev_path, "w") as f:
    json.dump(ev, f, indent=2)

for s in ("tumor", "normal"):
    o = out[s]
    print(f"== {s}: alt reads (base G at locus) =")
    for r in o["alt_reads"]:
        print("  ", r)
    print("   ref bg:", o["ref_mm_background"])
    print("   alt extra-mm offsets (non-locus):", o["alt_extra_mm_offsets"])
print("normal alt read names:", out["normal"]["alt_name_list"])
print("tumor alt read names:", out["tumor"]["alt_name_list"])