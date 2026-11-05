"""Custom read-level checks for VAR0268 (chr14:23248351 C>T), run alongside the
shared extractor. Uses the shared bam_access helper only. No labels, no web/DB."""
import sys, os, json, statistics as st
from collections import Counter

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr14", 23248351, "C", "T"
POS0 = POS1 - 1

out = {}

def summarize(bam, name):
    reads = list(bam.fetch(CHROM, POS0, POS1))
    per_read = []
    ref_nm, alt_nm = [], []
    ref_bq_all, alt_bq_all = [], []
    mq_ref, mq_alt = [], []
    ref_strand = Counter()
    alt_strand = Counter()
    alt_end_dist, ref_near_end5, ref_near_end10, alt_near_end10 = [], 0, 0, 0
    frag_starts, dup, sec = set(), 0, 0
    for r in reads:
        if r.is_secondary or r.is_supplementary:
            sec += 1
            continue
        if r.is_duplicate:
            dup += 1
            continue
        if r.reference_start is None:
            continue
        # find query offset for POS0
        seq, quals = r.query_sequence, r.query_qualities
        if seq is None:
            continue
        try:
            qpos = r.get_reference_positions(full_length=False).index(POS0)
        except (ValueError, AttributeError):
            qpos = None
        base = bq = None
        if qpos is not None:
            base = seq[qpos].upper()
            if quals is not None:
                bq = int(quals[qpos])
        qlen = r.query_length or len(seq)
        try:
            nm = int(r.get_tag("NM"))
        except KeyError:
            nm = None
        end_dist = min(qpos, qlen - 1 - qpos) if qpos is not None else None
        if base is not None and base == ALT:
            alt_nm.append(nm); alt_bq_all.append(bq); mq_alt.append(r.mapping_quality)
            alt_strand["-" if r.is_reverse else "+"] += 1
            if end_dist is not None:
                alt_end_dist.append(end_dist)
                if end_dist < 10:
                    alt_near_end10 += 1
            frag_starts.add(r.reference_start)
        elif base is not None and base == REF:
            ref_nm.append(nm); ref_bq_all.append(bq); mq_ref.append(r.mapping_quality)
            ref_strand["-" if r.is_reverse else "+"] += 1
            if end_dist is not None:
                if end_dist < 5:
                    ref_near_end5 += 1
                if end_dist < 10:
                    ref_near_end10 += 1
        entry = dict(base=base, bq=bq, mapq=int(r.mapping_quality), nm=nm,
                     strand="-" if r.is_reverse else "+", end_dist=end_dist,
                     start=int(r.reference_start), qlen=qlen)
        per_read.append(entry)

    def agg(v):
        v = [x for x in v if x is not None]
        if not v:
            return dict(n=0)
        return dict(n=len(v), mean=round(float(st.mean(v)), 3),
                    median=round(float(st.median(v)), 3), min=float(min(v)), max=float(max(v)))

    out[name] = dict(
        primary_depth=len(per_read),
        alt_read_count=len(alt_bq_all),
        ref_read_count=len(ref_bq_all),
        alt_strand=dict(alt_strand),
        ref_strand=dict(ref_strand),
        alt_bq=agg(alt_bq_all), ref_bq=agg(ref_bq_all),
        alt_mq=agg(mq_alt), ref_mq=agg(mq_ref),
        alt_nm=agg(alt_nm), ref_nm=agg(ref_nm),
        ref_nm_hist=Counter(ref_nm),
        alt_nm_hist=Counter(alt_nm),
        alt_distinct_frag_starts=sorted(frag_starts),
        alt_near_end_lt10=alt_near_end10,
        ref_near_end_lt5=ref_near_end5,
        ref_near_end_lt10=ref_near_end10,
        alt_end_dist=agg(alt_end_dist),
        dup=dup, sec_sup=sec,
        ref_reads_by_nm=None,
        per_read=per_read,
    )

summarize(bam_access.open_tumor(), "tumor")
summarize(bam_access.open_normal(), "normal")

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0268/custom_checks.json", "w") as fh:
    json.dump(out, fh, indent=1, default=lambda o: dict(o) if isinstance(o, Counter) else str(o))

for name in ("tumor", "normal"):
    s = out[name]
    print(f"== {name} == primary_depth={s['primary_depth']} alt={s['alt_read_count']} ref={s['ref_read_count']}")
    print("  alt BQ:", s["alt_bq"], " ref BQ:", s["ref_bq"])
    print("  alt MQ:", s["alt_mq"], " ref MQ:", s["ref_mq"])
    print("  alt NM:", s["alt_nm"], s["alt_nm_hist"])
    print("  ref NM:", s["ref_nm"], s["ref_nm_hist"])
    print("  alt strand:", s["alt_strand"], " ref strand:", s["ref_strand"])
    print("  alt distinct frag starts:", s["alt_distinct_frag_starts"], "near-end<10 alt:", s["alt_near_end_lt10"], "ref near-end<10:", s["ref_near_end_lt10"])
    print("  dup:", s["dup"], "sec/supp:", s["sec_sup"])
print("wrote custom_checks.json")