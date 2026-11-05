import os, sys, json, collections
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import pysam
from bam_access import open_tumor, open_normal

CHROM, POS = "chr5", 99029328  # 1-based
POS0 = POS - 1
HALF = 25

bt, bn = open_tumor(), open_normal()

def window_pile(bam):
    """Per-position consensus tallies across +/-HALF window (nofilter stepper)."""
    out = {}
    for col in bam.pileup(CHROM, POS0-HALF, POS0+HALF+1, truncate=False,
                          stepper="nofilter", max_depth=1_000_000,
                          min_base_quality=0, ignore_overlaps=False):
        p = col.reference_pos
        b = collections.Counter()
        indels = 0
        for pr in col.pileups:
            a = pr.alignment
            if a.is_secondary or a.is_supplementary or a.is_qcfail:
                continue
            qp = pr.query_position
            if qp is None and (pr.indel or 0) != 0:
                indels += 1
            if qp is not None and a.query_sequence is not None:
                b[a.query_sequence[qp].upper()] += 1
        out[p] = dict(counts=dict(b), indel_events=indels, depth=sum(b.values()))
    return out

tw, nw = window_pile(bt), window_pile(bn)

rows = []
for p in sorted(tw):
    n_counts = nw.get(p, {}).get("counts", {})
    n_depth = sum(n_counts.values())
    n_cons = max(n_counts, key=lambda k: (n_counts[k], k)) if n_depth else None
    t_counts = tw[p]["counts"]
    t_depth = tw[p]["depth"]
    other = t_depth - t_counts.get(n_cons, 0) if n_cons else None
    frac = round(other / t_depth, 3) if (t_depth and n_cons) else None
    d_indel = tw[p]["indel_events"]; n_indel = nw.get(p, {}).get("indel_events", 0)
    if abs(POS0 - p) <= 12:
        rows.append(dict(pos=p+1, ref_offset=p-POS0, normal_consensus=n_cons,
                         normal_depth=n_depth, tumor_depth=t_depth,
                         tumor_nonconsensus=other, tumor_nonconsensus_frac=frac,
                         tumor_alt_A=t_counts.get("A",0), indel_event_reads_tumor=d_indel,
                         indel_event_reads_normal=n_indel))

# full-window summary: any position where tumor disagrees with normal consensus at >10%?
flagged = [r for r in rows for r in [rows]]
rows_all = []
for p in sorted(tw):
    n_counts = nw.get(p, {}).get("counts", {})
    n_depth = sum(n_counts.values())
    if n_depth < 10:
        continue
    n_cons = max(n_counts, key=lambda k: (n_counts[k], k))
    t_counts = tw[p]["counts"]
    t_depth = tw[p]["depth"]
    other = t_depth - t_counts.get(n_cons, 0)
    frac = other / t_depth if t_depth else 0
    rows_all.append(dict(pos=p+1, offset=POS0-p, cons=n_cons, n_depth=n_depth,
                         t_depth=t_depth, t_other=other, frac=round(frac,3),
                         indel_t=tw[p]["indel_events"]))

# tumor reads at site: full detail incl. base, mate info, the non-A read
reads = []
for col in bt.pileup(CHROM, POS0, POS0+1, truncate=True, stepper="nofilter",
                     max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
    if col.reference_pos != POS0:
        continue
    for pr in col.pileups:
        a = pr.alignment
        if a.is_secondary or a.is_supplementary or a.is_qcfail:
            continue
        qp = pr.query_position
        base = a.query_sequence[qp].upper() if (qp is not None and a.query_sequence) else None
        bq = int(a.query_qualities[qp]) if (qp is not None and a.query_qualities is not None) else None
        reads.append(dict(base=base, bq=bq, mapq=a.mapping_quality, dup=a.is_duplicate,
                          cigar=a.cigarstring,
                          nm=(a.get_tag("NM") if a.has_tag("NM") else None),
                          start=a.reference_start))

nonA = [r for r in reads if r["base"] not in ("A",)]
cigar_variety = collections.Counter(r["cigar"] for r in reads if r["cigar"] and r["cigar"] not in (None,))
import re
def _softclip_len(a):  # local
    return sum(l for op, l in (a.cigartuples or []) if op == 4)
# indels at the site, per read (0 = insertion, -1 = deletion)
ind = collections.Counter()
for col in bt.pileup(CHROM, POS0, POS0+1, truncate=True, stepper="nofilter",
                     max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
    if col.reference_pos != POS0: continue
    for pr in col.pileups:
        a = pr.alignment
        if a.is_secondary or a.is_supplementary: continue
        ind[(pr.indel)] += 1

extra = dict(
    window_rows=rows_all,
    window_summary=dict(
        n_positions=len(rows_all),
        positions_tumor_nonconsensus_frac_gt_10pct=[r["pos"] for r in rows_all if r["frac"] > 0.10],
        positions_tumor_indel_event_reads_gt_0=[r["pos"] for r in rows_all if r["indel_t"] > 0],
    ),
    site_reads=dict(
        n_primary=len(reads),
        base_counter=collections.Counter(r["base"] for r in reads),
        nonA_reads=nonA[:10],
        n_unique_cigars=len(cigar_variety),
        cigar_variety=cigar_variety.most_common(10),
        indel_at_site=ind,
    ),
)

out = os.path.join(os.path.dirname(os.path.abspath(__file__)), "extra_features.json")
with open(out, "w") as fh:
    json.dump(extra, fh, indent=2, default=lambda o: dict(o) if isinstance(o, collections.Counter) else str(o))
print(json.dumps({k: extra[k] for k in ("window_summary",)}, indent=1))
print(json.dumps(extra["site_reads"], indent=1, default=str))
bt.close(); bn.close()
