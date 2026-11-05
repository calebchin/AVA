import pysam, sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CH, POS = "chr7", 150404179  # 1-based POS, site index = POS-1 (0-based)

def mismatches(read, refseq_for=None):
    """mismatch list via MD tag if available, else per-position consensus.
    returns list of (refpos1, refbase, readbase, bq)"""
    if read.has_tag("MD"):
        out = []
        md = read.get_tag("MD")
        import re
        pos = read.reference_start
        qi = 0
        ci = 0
        # parse MD with cigartuples to skip insertions
        ops = read.cigartuples
        oi = 0
        for tok in re.findall(r"\d+|[ACGTNacgtn]+|\^", md):
            if tok == "^":
                continue
            m = re.match(r"\d+", tok)
            if m:
                n = int(tok)
                pos += n
                # advance query past n matches, skipping insertions
                adv = n
                while adv > 0 and oi < len(ops):
                    op, ln = ops[oi]
                    if op == 0 or op == 7 or op == 8:
                        take = min(ln, adv)
                        qi += take; oi += take if take == ln else 0
                        if take == ln: oi += 1
                        adv -= take
                    elif op == 1:
                        qi += ln
                    elif op == 4:
                        qi += ln
                    elif op == 2:
                        pos += ln
                    if adv > 0 and oi < len(ops) and oi == oi:
                        pass
                continue
            else:
                # letters = substitutions at successive positions
                for ch in tok:
                    # skip insertions in query
                    while oi < len(ops) and ops[oi][0] == 1:
                        qi += ops[oi][1]; oi += 1
                    b = read.query_sequence[qi]; bq = read.query_qualities[qi]
                    out.append((pos+1, ch.upper(), b, bq))
                    pos += 1; qi += 1
        return out
    return []
def scan(sample, label):
    bf = open_tumor() if sample=="tumor" else open_normal()
    site = POS - 1
    reads = [r for r in bf.fetch(CH, site-1, site) if not r.is_unmapped]
    print(f"=== {label}: {len(reads)} reads overlapping site ===")
    alt_reads, ref_reads = [], []
    for r in reads:
        if r.is_secondary or r.is_supplementary: continue
        b = next((p for p in r.get_aligned_pairs(matches_only=False) if p[0] is not None and p[1]==site), None)
        # use pileup-style base
        idx = site - r.reference_start
        # compute base at site from aligned pairs
        base, bq = None, None
        for p in r.get_aligned_pairs(matches_only=True):
            if p[1] == site:
                base = r.query_sequence[p[0]]; bq = r.query_qualities[p[0]]
        if base is None: continue
        tgt = {"A":"A","G":"G","T":"T","C":"C"}["A"] if False else None
        is_alt = base == "A"
        (alt_reads if is_alt else ref_reads).append((r, base, bq))
    print(f"n reads with base at site: alt={len(alt_reads)} ref={len(ref_reads)}")
    for r, base, bq in alt_reads:
        mm = mismatches(r)
        print(f"\n-- ALT read {r.query_name} dir={'+' if r.is_forward else '-'} len={r.infer_read_length()} "
              f"start={r.reference_start+1} end={r.reference_end} bq_site={bq} MQ={r.mapping_quality} "
              f"mate_tid={r.next_reference_id} matepos={r.next_reference_start+1} dup={r.is_duplicate} "
              f"proper={r.is_proper_pair} NM={r.get_tag('NM') if r.has_tag('NM') else None}")
        print("   all mismatches (refpos, ref, read, BQ):", mm)
    # baseline: mismatch burden in ref reads
    mm_ref = [len(mismatches(r)) for r,_,_ in ref_reads]
    mq_ref = [r.mapping_quality for r,_,_ in ref_reads]
    import statistics as st
    print(f"\nREF reads n={len(mm_ref)} mismatch-count median={st.median(mm_ref) if mm_ref else None} mean={st.mean(mm_ref) if mm_ref else None:.2f} max={max(mm_ref) if mm_ref else None}")
    print(f"REF MQ min={min(mq_ref)}")
    # forward/rev split of ref reads and BQ dist at site
    fr = {}
    bqs = {}
    for r, base, bq in ref_reads:
        d = "+" if r.is_forward else "-"
        fr[d] = fr.get(d, 0) + 1
        bqs.setdefault(d, []).append(bq)
    print(f"REF strand: {fr}")
    for d, v in bqs.items():
        print(f"  ref BQ on {d}: median={st.median(v)} min={min(v)} n_lt20={sum(1 for x in v if x<20)}/{len(v)}")
    # window pileup: count non-ref bases per strand in +/- 20bp to gauge local error rate
    print("\n-- neighborhood non-ref scan +/-20bp (tumor) --")
    for p in range(site-20, site+21):
        if p == site: continue
        cnt = {}
        for r in reads:
            if r.is_secondary or r.is_supplementary: continue
            base = None
            for pp in r.get_aligned_pairs(matches_only=True):
                if pp[1] == p: base = r.query_sequence[pp[0]]
            if base is None: continue
            rb = None
            # ref base: assume from read majority; simpler: count bases
            rd = "+" if r.is_forward else "-"
            cnt.setdefault(base, []).append(rd)
        refb = None
        for r,_,_ in ref_reads:
            for pp in r.get_aligned_pairs(matches_only=True):
                if pp[1] == p: refb = r.query_sequence[pp[0]]; break
            if refb: break
        nonref = {k:v for k,v in cnt.items() if k != refb}
        if nonref:
            print(f"  pos {p+1}: ref={refb}, nonref={ {k:(len(v), sum(1 for x in v if x=='-')) for k,v in nonref.items()} }")
    bf.close()

scan("tumor", "TUMOR")
scan("normal", "NORMAL")
