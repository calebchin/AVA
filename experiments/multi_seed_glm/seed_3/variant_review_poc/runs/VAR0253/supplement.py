"""Supplementary read-level checks for VAR0253 (chr21:13115661 T>G).

Derived from the shared extractor's approach (bam_access for alignment access),
but computing custom features:
  1. MQ distribution of REF reads split by strand (does MQ~25 occur commonly for refs?)
  2. Fragment insert sizes of alt vs ref reads
  3. Mini-pileup in a +/-60bp window: other recurrent non-ref alleles (context)
  4. Per-base BQs of alt reads around the variant (neighbor quality)
  5. Whether alt reads' mates also reach the locus (independent molecular support)
"""
import sys, os, collections, statistics as st

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import VAR0253_bam_access as ba

CHROM, POS, REF, ALT = "chr21", 13115661, "T", "G"  # POS is 1-based
P0 = POS - 1  # 0-based

def refbase_at(read, p0):
    return read.query_sequence[p0 - read.reference_start] \
        if read.query_sequence and read.reference_start <= p0 < read.reference_end else None

def bq_at(read, p0):
    qi = p0 - read.reference_start
    return read.query_qualities[qi] if 0 <= qi < len(read.query_qualities) else None

def scan(name, fh):
    print(f"===== {name} =====")
    reads = [r for r in fh.fetch(CHROM, P0 - 60, P0 + 60) if not r.is_unmapped]
    # 1. per-read view AT the locus by allele
    fwd, rev = [], []
    mq_by_allele = {"ref_f": [], "ref_r": [], "alt_f": [], "alt_r": []}
    for r in reads:
        if r.is_duplicate or r.is_secondary or r.is_supplementary:
            continue
        b = refbase_at(r, P0)
        if b is None:
            continue
        key = None
        if b == REF:
            key = "ref_f" if not r.is_reverse else "ref_r"
        elif b == ALT:
            key = "alt_f" if not r.is_reverse else "alt_r"
        if key:
            mq_by_allele[key].append(r.mapping_quality)
    for k, v in mq_by_allele.items():
        if v:
            print(f"  {k}: n={len(v)} MQ med={st.median(v)} min={min(v)} max={max(v)} "
                  f"hist={sorted(collections.Counter(v).items())}")
    # 2. insert sizes
    ins = {"ref": [], "alt": []}
    for r in reads:
        if r.is_duplicate or r.is_secondary or r.is_supplementary or not r.is_proper_pair:
            continue
        b = refbase_at(r, P0)
        if b == REF:
            ins["ref"].append(max(r.template_length, -r.template_length))
        elif b == ALT:
            ins["alt"].append(max(r.template_length, -r.template_length))
    for k, v in ins.items():
        if v:
            print(f"  insert_sizes[{k}]: n={len(v)} med={st.median(v)} vals={sorted(v)[:12]}")
    # 3. window pileup: any other recurrent non-ref bases in +/-60bp
    win = collections.Counter()
    for r in reads:
        if r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_unmapped:
            continue
        if r.mapping_quality < 10:
            continue
        seq, qual = r.query_sequence, r.query_qualities
        for qp in range(len(seq)):
            rp = r.reference_start + qp
            if rp == P0 or not (P0 - 60 <= rp <= P0 + 60):
                continue
            b = seq[qp]
            if b in "ACGTacgt":
                b = b.upper()
            else:
                continue
            if qual is None or qual[qp] < 20:
                continue
            win[(rp, b)] += 1
    # depth per position to spot strong non-ref minority alleles
    depth = collections.Counter()
    for r in reads:
        if r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_unmapped:
            continue
        for qp in range(len(r.query_sequence or "")):
            rp = r.reference_start + qp
            if P0 - 60 <= rp <= P0 + 60:
                depth[rp] += 1
    interesting = []
    for (rp, b), c in win.items():
        d = depth.get(rp, 0) or 1
        if b != REF and c >= 4 and c / d >= 0.20 and rp != P0:
            interesting.append((rp, b, c, d))
    if interesting:
        print("  other minority alleles>=20%&>=4 reads in +/-60bp:",
              sorted(interesting)[:10])
    else:
        print("  other minority alleles>=20%&>=4 reads in +/-60bp: NONE")
    # 4. alt reads detail: nm, mate pos, cigar ops besides M
    print("  alt-read detail:")
    for r in reads:
        b = refbase_at(r, P0)
        if b == ALT:
            print(f"    start={r.reference_start} strand={'-' if r.is_reverse else '+'} "
                  f"MQ={r.mapping_quality} BQ={bq_at(r,P0)} NM={r.get_tag('NM') if r.has_tag('NM') else '?'} "
                  f"mq={r.next_reference_id}:{r.next_reference_start} "
                  f"proper={r.is_proper_pair} cigar={r.cigarstring[:40]}")
    # 5. per-read NM of ref reads (context of mismatch burden)
    nms = [r.get_tag("NM") if r.has_tag("NM") else None for r in reads
           if not (r.is_duplicate or r.is_secondary or r.is_supplementary)]
    nms = [x for x in nms if x is not None]
    if nms:
        print(f"  all-reads NM: med={st.median(nms)} mean={st.mean(nms):.2f} "
              f"hist={sorted(collections.Counter(nms).items())}")

for nm, opener in (("TUMOR", ba.open_tumor), ("NORMAL", ba.open_normal)):
    fh = opener()
    scan(nm, fh)
    fh.close()