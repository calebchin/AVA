import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
from collections import Counter

CHROM, POS, REF, ALT = "chr7", 12010615, "G", "A"

def dump(path_sample, fh):
    print(f"===== {path_sample} =====")
    for r in fh.fetch(CHROM, POS - 1, POS):
        if r.is_unmapped or r.is_secondary or r.is_supplementary:
            continue
        seq = r.query_sequence
        if seq is None:
            continue
        # find query index overlapping POS (0-based POS-1)
        p = POS - 1
        qpos = r.get_reference_positions()
        # cheap: use full-position list only if not too costly; fetch is single locus
        idx = None
        rp = r.reference_start
        qidx = p - rp
        # walk cigar for accuracy
        qi, ri = 0, r.reference_start
        idx = None
        cigar = r.cigartuples or []
        for op, ln in cigar:
            if op in (0, 7, 8):
                if ri <= p < ri + ln:
                    idx = qi + (p - ri)
                    break
                ri += ln; qi += ln
            elif op in (2, 3):
                ri += ln
            elif op in (1, 4):
                qi += ln
            elif op == 6:
                qi += ln
        if idx is None:
            continue
        base = seq[idx]
        bq = r.query_qualities[idx] if r.query_qualities is not None else -1
        if base == ALT or (base == REF and bq >= 0 and False):
            pass
        if base == ALT:
            print(f"ALT-READ strand={'+' if not r.is_reverse else '-'} start={r.reference_start} cig={r.cigarstring}")
            print(f"   name={r.query_name} NM={r.get_tag('NM') if r.has_tag('NM') else '?'} bq_alt={bq} mapq={r.mapping_quality} dup={r.is_duplicate}")
            # mismatches vs ref along CIGAR not easy; show NM again and positions of other mismatches via ref positions
            print(f"   seq_near(10bp flank): {seq[max(0,idx-10):idx+11]}")
    # window context: alt counts at nearby positions for reads overlapping this locus
    print("--- window alt-allele context +-15bp (per-sample top counts) ---")
    cnt = {}
    starts = Counter()
    for r in fh.fetch(CHROM, POS - 16, POS + 15):
        if r.is_unmapped or r.is_secondary or r.is_supplementary:
            continue
        seq = r.query_sequence
        if seq is None:
            continue
        rp, qi, ri = 0, 0, r.reference_start
        for op, ln in (r.cigartuples or []):
            if op in (0, 7, 8):
                for k in range(ln):
                    p = ri + k
                    if POS - 15 <= p <= POS + 15:
                        if seq[qi + k] != "G" if False else False:
                            pass
                        cnt.setdefault(p, Counter())[seq[qi + k]] += 1
                ri += ln; qi += ln
            elif op in (2, 3):
                ri += ln
            elif op in (1, 4, 6):
                qi += ln
    for p in sorted(cnt):
        c = cnt[p]
        refb = "G" if p == POS - 1 else "?"
        tot = sum(c.values())
        dom, dn = c.most_common(1)[0]
        if dn / tot < 0.98:
            print(f"  pos {p+1} (1-based) tot={tot} {dict(c)}")
    print()

for name, opener in (("TUMOR", open_tumor), ("NORMAL", open_normal)):
    fh = opener()
    dump(name, fh)
    fh.close()