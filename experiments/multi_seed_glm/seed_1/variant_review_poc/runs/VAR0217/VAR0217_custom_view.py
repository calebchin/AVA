# VAR0217 custom read-level view (my own working copy / derivative analysis).
# Uses the shared bam_access helper (read-only) to open the alignment files.
# NOTE: each handle appears to support one streamed pass, so ALL features are
# derived from a SINGLE pileup over a 21bp window per sample.
import sys, json
from collections import Counter, defaultdict

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM = "chr13"
POS0 = 42710566          # 0-based target index
POS1 = 42710567          # 1-based
REF = "A"
ALT = "G"
WIN = 10

result = {}
for name, opener in (("tumor", open_tumor), ("normal", open_normal)):
    pos_by_read = defaultdict(dict)   # read name -> {offset (0..2WIN): (base, bq)}
    meta = {}                          # read name -> read-level info
    order = []                         # insertion order (for column iteration bookkeeping)
    bam = opener()
    try:
        # single pileup over the whole window; per-column, record each read's base
        for col in bam.pileup(CHROM, POS0 - WIN, POS0 + WIN + 1, min_baseq=0, min_mq=0,
                              truncate=False, ignore_overlaps=False,
                              stepper="nofilter"):
            for pr in col.pileups:
                r = pr.alignment
                if r.is_unmapped or r.is_secondary or r.is_supplementary or pr.is_refskip or pr.is_del:
                    continue
                qp = pr.query_position
                try:
                    base = r.query_sequence[qp].upper()
                    bq = r.query_qualities[qp]
                except Exception:
                    base, bq = None, None
                if r.query_name not in meta:
                    meta[r.query_name] = dict(
                        qname=r.query_name, strand="-" if r.is_reverse else "+",
                        mq=r.mapping_quality, dup=bool(r.is_duplicate),
                        start=r.reference_start,
                        nm=r.get_tag("NM") if r.has_tag("NM") else None,
                        als=r.query_alignment_start, ale=r.query_alignment_end)
                pos_by_read[r.query_name][col.reference_pos] = (base, bq, qp)
    finally:
        try:
            bam.close()
        except Exception:
            pass

    # per-read view at the target site
    rows = []
    for qn, d in pos_by_read.items():
        m = meta[qn]
        if POS0 not in d:
            continue
        base, bq, qp = d[POS0]
        if base == "*":
            rows.append(dict(qname=qn, base="*", strand=m["strand"], mq=m["mq"], bq=None,
                             qp=None, rlen=None, end_dist=None, dup=m["dup"],
                             start=m["start"], nm=m["nm"]))
            continue
        rlen = m["ale"]  # aligned length approx (query_alignment_end)
        end_dist = min(qp - m["als"], m["ale"] - 1 - qp)
        rows.append(dict(qname=qn, base=base, strand=m["strand"], mq=m["mq"], bq=bq,
                         qp=qp, rlen=rlen, end_dist=end_dist, dup=m["dup"],
                         start=m["start"], nm=m["nm"]))

    alt = [r for r in rows if r["base"] == ALT]
    ref = [r for r in rows if r["base"] == REF]
    oth = [r for r in rows if r["base"] not in (REF, ALT, None, "*")]

    ends_ref = sorted(r["end_dist"] for r in ref if r["end_dist"] is not None)
    ends_alt = sorted(r["end_dist"] for r in alt if r["end_dist"] is not None)
    ends_all = sorted(r["end_dist"] for r in rows if r["end_dist"] is not None)

    def pct(a, p):
        if not a:
            return None
        i = min(len(a) - 1, max(0, int(round((len(a) - 1) * p / 100))))
        return a[i]

    # mismatch profile within the window vs per-position consensus
    mism_window = {}
    for off in range(-WIN, WIN + 1):
        p0 = POS0 + off
        cnt = Counter()
        n = 0
        for qn, d in pos_by_read.items():
            if p0 in d and d[p0][0] is not None:
                cnt[d[p0][0]] += 1
                n += 1
        if n:
            mb, mc = cnt.most_common(1)[0]
            mism_window[off] = dict(depth=n, consensus=mb, cons_count=mc,
                                    mism_frac=round(1 - mc / n, 4), counts=dict(cnt))
        else:
            mism_window[off] = dict(depth=0)

    block = dict(
        rows_total=len(rows),
        n_ref=len(ref), n_alt=len(alt), n_other=len(oth),
        alt_read_table=[dict(qname=r["qname"], strand=r["strand"], mq=r["mq"], bq=r["bq"],
                             qp=r["qp"], rlen=r["rlen"], end_dist=r["end_dist"],
                             dup=r["dup"], start=r["start"], nm=r["nm"]) for r in alt],
        other_read_table=[dict(qname=r["qname"], base=r["base"], strand=r["strand"],
                               mq=r["mq"], bq=r["bq"], end_dist=r["end_dist"],
                               dup=r["dup"]) for r in oth],
        alt_within_5=len([r for r in alt if r["end_dist"] is not None and r["end_dist"] < 5]),
        alt_within_10=len([r for r in alt if r["end_dist"] is not None and r["end_dist"] < 10]),
        alt_within_30=len([r for r in alt if r["end_dist"] is not None and r["end_dist"] < 30]),
        ref_enddist_p10=pct(ends_ref, 10), ref_enddist_p25=pct(ends_ref, 25),
        ref_enddist_median=pct(ends_ref, 50), ref_enddist_p75=pct(ends_ref, 75),
        ref_frac_lt30=round(sum(1 for e in ends_ref if e < 30) / len(ends_ref), 4) if ends_ref else None,
        ref_frac_lt10=round(sum(1 for e in ends_ref if e < 10) / len(ends_ref), 4) if ends_ref else None,
        alt_enddist_median=pct(ends_alt, 50) if ends_alt else None,
        all_enddist_median=pct(ends_all, 50) if ends_all else None,
        readlen_min=min((r["rlen"] for r in rows if r["rlen"]), default=None),
        readlen_max=max((r["rlen"] for r in rows if r["rlen"]), default=None),
        dup_reads=len([r for r in rows if r["dup"]]),
        distinct_starts_all=len(set(r["start"] for r in rows)),
        mism_window=mism_window,
    )
    result[name] = block

out_path = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0217/custom_features.json"
with open(out_path, "w") as f:
    json.dump(result, f, indent=2)

for name, b in result.items():
    print(f"== {name}: n_ref={b['n_ref']} n_alt={b['n_alt']} n_other={b['n_other']} total={b['rows_total']}")
    print("   ref end-dist pct(10/25/50/75):", b["ref_enddist_p10"], b["ref_enddist_p25"],
          b["ref_enddist_median"], b["ref_enddist_p75"],
          "| frac<10:", b["ref_frac_lt10"], "frac<30:", b["ref_frac_lt30"])
    print("   alt end-dists:", [r["end_dist"] for r in b["alt_read_table"]],
          "| alt<5:", b["alt_within_5"], "alt<10:", b["alt_within_10"], "alt<30:", b["alt_within_30"])
    print("   alt rows:", b["alt_read_table"])
    print("   other rows:", b["other_read_table"])
    print("   readlen range:", b["readlen_min"], b["readlen_max"],
          "| dup among all reads:", b["dup_reads"],
          "| distinct starts (all reads):", b["distinct_starts_all"])
    hot = {d: v for d, v in b["mism_window"].items() if v["depth"] > 0 and v["mism_frac"] > 0.05}
    print("   window positions with >5% non-consensus:",
          {d: (v["mism_frac"], v["counts"]) for d, v in hot.items()})
print("wrote", out_path)