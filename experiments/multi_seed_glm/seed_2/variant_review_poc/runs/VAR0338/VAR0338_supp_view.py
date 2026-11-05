"""VAR0338 supplementary pileup-based view (my own copy; shared scripts untouched).

Uses pysam pileup columns (the extractor's approach) across a +/-70bp window to
build: (1) a high-MQ reference consensus with local base-composition context;
(2) per-read mismatch maps vs consensus for every read overlapping the locus,
so alt (C) reads can be checked for global misalignment; (3) ref-read NM
baseline to compare against alt-read NM.
"""
import sys, json, statistics
from collections import Counter, defaultdict

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CHROM, POS = "chr7", 97951035
WIN = 70
pos0 = POS - 1
w0, w1 = pos0 - WIN, pos0 + WIN + 1

def collect(sample):
    bam = bam_access.open_tumor() if sample == "tumor" else bam_access.open_normal()
    cols = defaultdict(list)          # refpos0 -> [(qname, base, bq, strand, mapq)]
    readinfo = {}                     # qname -> dict(mapq, nm, cigar, flags, start)
    for col in bam.pileup(CHROM, w0, w1, truncate=True, stepper="nofilter",
                          max_depth=100000, min_base_quality=0):
        rp0 = col.reference_pos
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_duplicate or aln.is_secondary or aln.is_supplementary:
                continue
            qname = aln.query_name
            if qname not in readinfo:
                readinfo[qname] = {
                    "mapq": aln.mapping_quality,
                    "nm": aln.get_tag("NM") if aln.has_tag("NM") else None,
                    "cigar": aln.cigarstring,
                    "strand": "-" if aln.is_reverse else "+",
                    "ref_start": aln.reference_start + 1,
                    "span": (aln.reference_end - aln.reference_start) if aln.reference_end else None,
                    "softclip": sum(l for op, l in (aln.cigartuples or []) if op == 4),
                }
            if not aln.is_unmapped and rp0 == pos0:
                readinfo[qname]["base_at_locus"] = None
            qpos = pr.query_position
            if qpos is not None and aln.query_sequence is not None:
                b = aln.query_sequence[qpos].upper()
                bq = aln.query_qualities[qpos] if aln.query_qualities is not None else None
                cols[rp0].append((qname, b, bq, readinfo.get(qname, {}).get("strand"), aln.mapping_quality))
                if qname in readinfo and rp0 == pos0:
                    readinfo[qname]["base_at_locus"] = b
    return cols, readinfo

out = {}
for sample in ("tumor", "normal"):
    cols, readinfo = collect(sample)
    # reference consensus from high-MQ reads (mapq>=30, bq>=20)
    cons = {}
    for rp0, hits in cols.items():
        c = Counter()
        for qname, b, bq, _, mq in hits:
            if mq >= 30 and bq is not None and bq >= 20:
                c[b] += 1
        tot = sum(c.values())
        if tot >= 10:
            top = c.most_common(1)[0]
            cons[rp0] = (top[0], top[1] / tot, tot)
    ctx = "".join(cons.get(p, ("N",))[0] for p in range(pos0 - 15, pos0 + 16))
    ref_mm_per_read = []
    alt_reads_names = [q for q, d in readinfo.items() if d.get("base_at_locus") == "C"]
    ref_reads_names = [q for q, d in readinfo.items() if d.get("base_at_locus") == "T"]
    # per-read mismatch maps vs consensus (locus read only; consensus may be T here)
    def mm_map(qname):
        d = {}
        for rp0 in range(w0, w1):
            cc = cons.get(rp0)
            if not cc:
                continue
            refb = cc[0]
            if cc[1] < 0.9:
                continue
            for qname2, b, bq, _, _ in cols.get(rp0, []):
                if qname2 != qname:
                    continue
                if b != refb:
                    d.setdefault(rp0 + 1, (refb, b, bq))
        return d

    alt_detail = []
    for q in alt_reads_names:
        d = readinfo[q]
        mmd = mm_map(q)
        alt_detail.append({"qname": q, **{k: d[k] for k in ("mapq", "nm", "cigar", "strand", "ref_start", "span", "softclip")},
                           "mismatches_vs_consensus_in_window": {str(p): v for p, v in sorted(mmd.items())}})
    ref_mm = []
    for q in ref_reads_names:
        ref_mm.append((readinfo[q].get("nm"), len(mm_map(q))))
    nms = [n for n, _ in ref_mm if n is not None]
    out[sample] = {
        "n_reads_in_window": len(readinfo),
        "reads_overlapping_locus": len([q for q, d in readinfo.items() if d.get("base_at_locus") is not None]),
        "locus_base_counts_highMQ": {b: n for b, n in Counter(cons.get(pos0, ("",))[0] and () or ()).items()} if False else None,
        "consensus_locus": cons.get(pos0),
        "context_31bp_after": ctx,
        "consensus_straddle_7bp_left": "".join(cons.get(p, ("N",))[0] for p in range(pos0 - 7, pos0)),
        "consensus_straddle_7bp_right": "".join(cons.get(p, ("N",))[0] for p in range(pos0 + 1, pos0 + 8)),
        "n_alt_reads": len(alt_reads_names),
        "alt_read_detail": alt_detail,
        "ref_reads_n": len(ref_reads_names),
        "ref_nm_median": statistics.median(nms) if nms else None,
        "ref_nm_mean": round(statistics.mean(nms), 2) if nms else None,
        "ref_inwindow_mm_median": statistics.median([m for _, m in ref_mm]) if ref_mm else None,
    }

out["locus_base_counts_highMQ_tumor"] = None
# locus base counts among MQ>=30 explicitly
cols_t, _ = collect("tumor")
c = Counter()
for qname, b, bq, _, mq in cols_t.get(pos0, []):
    if mq >= 30 and (bq is None or bq >= 20):
        c[b] += 1
out["locus_base_counts_highMQ_tumor"] = dict(c)

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0338/evidence_supp.json", "w") as f:
    json.dump(out, f, indent=2)

for s in ("tumor", "normal"):
    d = out[s]
    print(f"== {s} == consensus@locus={d['consensus_locus']} context={d['consensus_straddle_7bp_left']}[{d['consensus_locus'][0] if d['consensus_locus'] else 'N'}]{d['consensus_straddle_7bp_right']}")
    print(f"   reads_locus={d['reads_overlapping_locus']} alt_reads={d['n_alt_reads']} ref_reads={d['ref_reads_n']}")
    for a in d["alt_read_detail"]:
        print("   ALT:", a["qname"], "strand", a["strand"], "mapq", a["mapq"], "nm", a["nm"], "span", a["span"], "start", a["ref_start"], "mm_vs_cons:", a["mismatches_vs_consensus_in_window"])
    print(f"   ref NM median={d['ref_nm_median']} mean={d['ref_nm_mean']} inwindow_mm_median={d['ref_inwindow_mm_median']}")
print("tumor locus bases MQ>=30:", out["locus_base_counts_highMQ_tumor"])