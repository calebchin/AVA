#!/usr/bin/env python3
# VAR0047 probe3: per-read mismatch vs normal consensus, 1-based, alt vs ref reads.
import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

CHROM, POS, REF, ALT = "chr8", 70554019, "A", "T"
POS0 = POS - 1
bn = bam_access.open_normal()
bt = bam_access.open_tumor()

# 1) normal consensus over 1-based [70553999, 70554039]
cons = collections.defaultdict(collections.Counter)
qualsum = collections.defaultdict(list)
for r in bn.fetch(CHROM, POS0 - 20, POS + 20):
    if r.is_unmapped or r.is_duplicate or r.is_secondary or r.is_supplementary:
        continue
    for p, b, q in zip(r.get_reference_positions(), r.query_sequence, r.query_qualities):
        if p is not None and POS0 - 20 <= p < POS + 20:
            cons[p][b] += 1
            qualsum[p].append(q)
refseq = {p: c.most_common(1)[0][0] for p, c in cons.items()}
print("NORMAL consensus (1-based pos:base, depth>=5):")
for p in sorted(refseq):
    print(f"  {p+1}: {refseq[p]} (n={sum(cons[p].values())})")

# 2) per tumor read: mismatches vs this consensus
for label, bam in (("TUMOR", bt),):
    alts, refs = [], []
    for r in bam.fetch(CHROM, POS0 - 30, POS + 30):
        if r.is_unmapped or r.is_duplicate or r.is_secondary or r.is_supplementary:
            continue
        rp = r.get_reference_positions()
        if POS0 not in rp:
            continue
        qs = r.query_sequence; ql = r.query_qualities
        mism = [(p + 1, qs[i], ql[i]) for i, p in enumerate(rp)
                if p is not None and p in refseq and qs[i] != refseq[p]]
        rec = dict(isalt=qs[rp.index(POS0)] == ALT, start=r.reference_start,
                   rev=r.is_reverse, read2=r.is_read2, nm=r.get_tag("NM") if r.has_tag("NM") else None,
                   len=len(qs), off=rp.index(POS0), mism=mism,
                   bqvar=ql[rp.index(POS0)])
        (alts if rec["isalt"] else refs).append(rec)
    print(f"\n== {label}: ref reads n={len(refs)}, alt reads n={len(alts)}")
    tot_m = [len(x["mism"]) for x in refs]
    print(f"REF reads: total mismatch-rate: mean={sum(tot_m)/len(tot_m):.2f} per read, reads with any mismatch: {sum(1 for x in refs if x['mism'])}, reads with mismatch within +-6bp of variant: {sum(1 for x in refs if any(abs(p - POS) <= 6 for p, _, _ in x['mism']) and abs(x['start']+x['off']+1 - POS) < 500)}")
    for i, a in enumerate(alts):
        near = [(p, b, q) for p, b, q in a["mism"] if abs(p - POS) <= 10]
        print(f"ALT{i}: start={a['start']+1} read2={a['read2']} rev={a['rev']} len={a['len']} off={a['off']} bq@var={a['bqvar']} nm={a['nm']} total_mism_vs_normcons={len(a['mism'])} near(+/-10): {near}")
    # per-position alt vs ref agreement within +-10
    print("\nPer-position: alt-read non-consensus count (1-based):")
    pos_mism = collections.Counter(); pos_tot = collections.Counter()
    for a in alts:
        d = {p: (b, q) for p, b, q in a["mism"]}
        for p in range(POS - 10, POS + 10):
            pos_tot[p] += 1
            if p in d:
                pos_mism[p] += 1
    for p in range(POS - 10, POS + 10):
        print(f"  {p}: refbase={refseq.get(p-1, '?')} alt-reads={pos_tot[p]} mismatches={pos_mism[p]}")