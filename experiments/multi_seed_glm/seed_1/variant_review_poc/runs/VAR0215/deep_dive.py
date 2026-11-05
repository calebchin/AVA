#!/usr/bin/env python
"""Custom deep-dive v3 for VAR0215 chr16:35201211 T>C — read-level only. No labels.
Single fetch() over +/-WIN; consensus + per-read details computed locally.
Outputs: deep_dive.json
"""
import sys, json, time
from collections import Counter, defaultdict

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS1 = "chr16", 35201211
POS0 = POS1 - 1
REF, ALT = "T", "C"
WIN = 40
CTX = 6

def primary(aln):
    return not (aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail)

def fetch_window(bam, start, end, tries=4):
    last = None
    for i in range(tries):
        try:
            return list(bam.fetch(CHROM, start, end))
        except Exception as e:
            last = e
            time.sleep(2 * (i + 1))
    raise RuntimeError(f"fetch failed after {tries} tries: {last}")

def profile(bam, label):
    reads = [a for a in fetch_window(bam, POS0 - WIN, POS0 + WIN + 1) if primary(a)]
    # consensus per column
    cols = defaultdict(Counter)
    for a in reads:
        seq = a.query_sequence
        if seq is None:
            continue
        qs = seq.upper()
        for q, r in a.get_aligned_pairs(matches_only=True):
            if r is not None and POS0 - WIN <= r <= POS0 + WIN and q is not None:
                cols[r][qs[q]] += 1
    consensus = {p: c.most_common(1)[0][0] for p, c in cols.items()}
    cons = {str(p - POS0): consensus.get(p, "?") for p in range(POS0 - CTX, POS0 + CTX + 1)}
    context = "".join(cons.get(str(i), "?") for i in range(-CTX, CTX + 1))

    alt_reads, ref_read_cycles = [], {"fwd": [], "rev": []}
    ref_nm_hist = Counter()
    ref_mm_reads = 0
    for a in fetch_window(bam, POS0 - 5, POS0 + 6):
        if not primary(a):
            continue
        seq = a.query_sequence
        if seq is None:
            continue
        # find query offset of POS0
        q = None
        for qq, rr in a.get_aligned_pairs(matches_only=True):
            if rr == POS0:
                q = qq
                break
        if q is None:
            continue
        qs = seq.upper()
        base = qs[q]
        qlen = a.query_length or len(seq)
        frac = round(q / (qlen - 1), 3) if qlen > 1 else 0.0
        mm = []
        for qq2, rr2 in a.get_aligned_pairs(matches_only=True):
            if rr2 is None or rr2 == POS0 or not (POS0 - WIN <= rr2 <= POS0 + WIN):
                continue
            rb = consensus.get(rr2)
            if rb is not None and qs[qq2] != rb:
                mm.append((rr2 - POS0, qs[qq2], rb))
        try:
            nm = int(a.get_tag("NM"))
        except KeyError:
            nm = None
        strand = "rev" if a.is_reverse else "fwd"
        rec = dict(name=a.query_name[:20], base=base, strand=strand,
                   is_read2=bool(a.is_read2),
                   bq=int(a.query_qualities[q]) if a.query_qualities else None,
                   mapq=int(a.mapping_quality), qpos=q, qlen=qlen, cycle_frac=frac,
                   ref_start=int(a.reference_start), ref_end=int(a.reference_end),
                   mate_start=int(a.next_reference_start),
                   insert=int(a.template_length), nm=nm,
                   other_mm_count=len(mm), other_mm=mm[:6])
        if base == ALT:
            alt_reads.append(rec)
        elif base == REF:
            ref_read_cycles[strand].append(frac)
            ref_nm_hist[nm] += 1
            if len(mm) > 0:
                ref_mm_reads += 1
    refcyc = {s: sorted((str(k), v) for k, v in Counter(round(f, 1) for f in v).items())
              for s, v in ref_read_cycles.items()}
    print(f"== {label}: context[-6..+6]={context}")
    print(f"   ref NM hist: {dict(ref_nm_hist)}; ref reads w/ other mismatches: {ref_mm_reads}")
    print(f"   ref cycle-frac hist: fwd={refcyc['fwd']} rev={refcyc['rev']}")
    print(f"   alt reads ({len(alt_reads)}):")
    for a in alt_reads:
        print(f"     {a['name']} {a['base']} {a['strand']} read2={int(a['is_read2'])} bq={a['bq']} mq={a['mapq']} "
              f"qpos={a['qpos']}/{a['qlen']} cyc={a['cycle_frac']} start={a['ref_start']} end={a['ref_end']} "
              f"mate={a['mate_start']} ins={a['insert']} nm={a['nm']} otherMM={a['other_mm_count']} {a['other_mm']}")
    print(f"   alt cycle fracs: {sorted(r['cycle_frac'] for r in alt_reads)}")
    return dict(context=context, consensus_window=cons, ref_nm_hist={str(k): v for k, v in ref_nm_hist.items()},
                ref_reads_with_other_mismatches=ref_mm_reads, ref_cycle_frac_hist=refcyc,
                alt_reads=alt_reads, alt_cycle_fracs=sorted(r["cycle_frac"] for r in alt_reads))

def main():
    bt = bam_access.open_tumor()
    bn = bam_access.open_normal()
    rep = {"tumor": profile(bt, "tumor"), "normal": profile(bn, "normal")}
    bt.close(); bn.close()
    with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0215/deep_dive.json", "w") as fh:
        json.dump(rep, fh, indent=2)

if __name__ == "__main__":
    main()