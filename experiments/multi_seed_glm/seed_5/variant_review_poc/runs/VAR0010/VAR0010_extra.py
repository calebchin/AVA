"""Custom extra features for VAR0010 chr17:12306364 G>A (read-level only).

Changes vs shared extractor: consensus-based per-read mismatch counts over a
120bp window, alt-read query-position placement, outlier read inspection,
normal-side low-BQ scan.
"""
import sys, os, json, statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access
from collections import Counter

CHROM, POS1, REF, ALT = "chr17", 12306364, "G", "A"
POS0 = POS1 - 1
W = 60


def collect(bam):
    pos0, pos1 = POS0 - W, POS0 + W + 1
    cols = {}   # refpos -> {qname: base}  (including '*')
    meta = {}   # qname -> aln info
    for col in bam.pileup(CHROM, pos0, pos1, truncate=False, stepper="nofilter",
                          max_depth=1000000, min_base_quality=0, ignore_overlaps=False):
        cp = col.reference_pos
        for pr in col.pileups:
            aln, qpos = pr.alignment, pr.query_position
            d = cols.setdefault(cp, {})
            if aln.query_name not in meta:
                try:
                    nm = int(aln.get_tag("NM"))
                except KeyError:
                    nm = None
                meta[aln.query_name] = dict(rev=bool(aln.is_reverse), mapq=int(aln.mapping_quality),
                                            nm=nm, dup=bool(aln.is_duplicate),
                                            sec=bool(aln.is_secondary or aln.is_supplementary))
            if qpos is None or aln.query_sequence is None:
                d[aln.query_name] = "*"
            else:
                d[aln.query_name] = aln.query_sequence[qpos].upper()
    # locus column, low-BQ inclusive, all reads incl dup/secondary
    locus_all = {}
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1000000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln, qpos = pr.alignment, pr.query_position
            if qpos is None or aln.query_sequence is None:
                locus_all[aln.query_name] = dict(base="*", bq=None, qpos=None,
                                                 qlen=aln.query_length or None)
                continue
            qlen = aln.query_length or len(aln.query_sequence)
            locus_all[aln.query_name] = dict(base=aln.query_sequence[qpos].upper(),
                                             bq=int(aln.query_qualities[qpos]),
                                             qpos=qpos, qlen=qlen)
    return cols, meta, locus_all


def consensus(cols, exclude_names):
    cons = {}
    for cp, d in cols.items():
        c = Counter(b for n, b in d.items() if n not in exclude_names and b != "*")
        if c:
            cons[cp] = c.most_common(1)[0][0]
    return cons


def summarize(name, bam):
    cols, meta, locus_all = collect(bam)
    primary = {n for n, m in meta.items() if not m["dup"] and not m["sec"]}
    alt_names = {n for n in primary if locus_all.get(n, {}).get("base") == ALT}
    ref_names = {n for n in primary if locus_all.get(n, {}).get("base") == REF}

    def per_read_mm(names):
        cons = consensus(cols, {n for n in names})
        rows = []
        for n in names:
            mm = 0
            for cp, d in cols.items():
                if cp == POS0 or n not in d:
                    continue
                b = d[n]
                if b == "*" or b == "N":
                    continue
                cb = cons.get(cp)
                if cb is not None and b != cb:
                    mm += 1
            rows.append((n, mm))
        return rows

    alt_mm = per_read_mm(alt_names)
    ref_mm = per_read_mm(ref_names)
    res = dict(
        sample=name,
        raw_counts=dict(total=len(locus_all),
                        bases=dict(Counter(r["base"] for r in locus_all.values())),
                        dup=sum(1 for m in meta.values() if m["dup"]),
                        sec=sum(1 for m in meta.values() if m["sec"])),
        nm_primary=dict(dist={k: sum(1 for n, m in meta.items() if n in primary and m["nm"] == k)
                              for k in sorted({m["nm"] for n, m in meta.items() if n in primary})}),
        alt_mm_extra=sorted(mm for _, mm in alt_mm),
        ref_mm_extra=sorted(mm for _, mm in ref_mm),
        alt_qpos=[dict(qpos=locus_all[n]["qpos"], qlen=locus_all[n]["qlen"],
                       frac=round(locus_all[n]["qpos"] / locus_all[n]["qlen"], 3),
                       rev=meta[n]["rev"], bq=locus_all[n]["bq"]) for n in alt_names],
        non_ref_any_bq=[dict(n=n, base=locus_all[n]["base"], bq=locus_all[n]["bq"],
                             mapq=meta[n]["mapq"], dup=meta[n]["dup"], sec=meta[n]["sec"],
                             nm=meta[n]["nm"])
                        for n, r in locus_all.items()
                        if r["base"] not in (REF, "*",) and n not in alt_names],
    )
    return res


out = {}
with bam_access.open_tumor() as bt:
    out["tumor"] = summarize("tumor", bt)
with bam_access.open_normal() as bn:
    out["normal"] = summarize("normal", bn)

with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "extra_features.json"), "w") as f:
    json.dump(out, f, indent=2)
print(json.dumps(out, indent=2))