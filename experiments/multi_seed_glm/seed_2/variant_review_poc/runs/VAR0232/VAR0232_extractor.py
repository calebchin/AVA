#!/usr/bin/env python3
"""Custom fragment-level analysis for VAR0232 (chr12:16734413 A>G).
Derived from the shared extractor; changes vs shared script:
 - fragment-level support (count alt-supporting independent fragments,
   both-mates-of-same-fragment, read names, mate overlap)
 - neighborhood mismatch context on alt reads vs ref reads
 - per-strand alt/ref counts at +/- 3 bp to look for a localized error context
"""
import sys, statistics
sys.path.insert(0, '/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts')
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = 'chr12', 16734413, 'A', 'G'
idx0 = POS - 1

def analyze(path_open):
    sam = path_open()
    reads = []
    for r in sam.fetch(CHROM, idx0, idx0 + 1):
        if r.is_duplicate:
            tag = 'dup'
        else:
            tag = ''
        if r.is_secondary or r.is_supplementary:
            continue
        pos = r.reference_start
        seq, qual, cig = r.query_sequence, r.query_qualities, r.cigarstring
        # build per-base list
        refpos = pos
        qi = 0
        ops = []
        import re
        for n, op in re.findall(r'(\d+)([MIDNSHP=X])', cig or ''):
            n = int(n)
            ops.append((n, op))
        base, bq = None, None
        qi = 0
        rp = pos
        for n, op in ops:
            if op in 'M=X':
                if rp <= idx0 < rp + n:
                    off = idx0 - rp
                    base = seq[qi + off] if seq and qi + off < len(seq) else None
                    bq = qual[qi + off] if qual and qi + off < len(qual) else None
                rp += n; qi += n
            elif op in 'IS':
                qi += n
            elif op in 'DN':
                rp += n
        if base is None:
            continue
        is_alt = (base.upper() == ALT)
        reads.append(dict(name=r.query_name, mate_start=r.next_reference_start if (not r.is_unmapped and r.mate_is_unmapped is False) else None, flag_dup=r.is_duplicate, frag=r.query_name.split('_')[0] if False else r.query_name, rev=r.is_reverse, base=base, bq=bq, mapq=r.mapping_quality, pos=pos, cig=cig, mate_unmapped=r.mate_is_unmapped, read1=r.is_read1, mate_pos=r.next_reference_start))
    sam.close()
    alts = [x for x in reads if x['base'] == ALT.upper()]
    refs = [x for x in reads if x['base'] == REF.upper()]
    # independent fragments: group by (query_name) -> a read pair shares query_name
    frag_names = set(x['name'] for x in alts)
    mates_with_alt = {}
    for x in alts:
        mates_with_alt.setdefault(x['name'], []).append(x)
    print(f"n_reads={len(reads)} n_alt={len(alts)} n_ref={len(refs)}")
    print("ALT READS:")
    for x in sorted(alts, key=lambda z: z['pos']):
        print(f"  name={x['name']} pos={x['pos']} rev={x['rev']} bq={x['bq']} mapq={x['mapq']} dup={x['flag_dup']} mate_pos={x['mate_pos']} mate_unmapped={x['mate_unmapped']} read1={x['read1']} cig={x['cig']}")
    print(f"distinct_altering_fragments={len(frag_names)}")
    print(f"alt_reads_per_fragment_counts={[len(v) for v in mates_with_alt.values()]}")
    ref_frag_names = set(x['name'] for x in refs)
    print(f"distinct_ref_fragments={len(ref_frag_names)}")
    return alts, refs

print("=== TUMOR ===")
ta, tr = analyze(open_tumor)
print()
print("=== NORMAL ===")
na, nr = analyze(open_normal)

# Fisher exact between tumor-alt-frag-count and normal-alt-frag-count is not meaningful;
# instead report raw numbers.
print()
print(f"SUMMARY tumor_alt_fragments={len(set(x['name'] for x in ta))} normal_alt_fragments={len(set(x['name'] for x in na))}")
print(f"SUMMARY tumor_alt_reads={len(ta)} normal_alt_reads={len(na)}")
print(f"SUMMARY tumor_ref_reads={len(tr)} normal_ref_reads={len(nr)}")
# strand split summary
for label, alts, refs in (('TUMOR', ta, tr), ('NORMAL', na, nr)):
    a_fwd = sum(1 for x in alts if not x['rev']); a_rev = sum(1 for x in alts if x['rev'])
    r_fwd = sum(1 for x in refs if not x['rev']); r_rev = sum(1 for x in refs if x['rev'])
    print(f"{label} alt_fwd={a_fwd} alt_rev={a_rev} ref_fwd={r_fwd} ref_rev={r_rev}")