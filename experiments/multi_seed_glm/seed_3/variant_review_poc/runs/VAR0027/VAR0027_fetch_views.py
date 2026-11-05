import sys, re
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
import bam_access
chrom = "chr14"
locus0 = 52812074   # 0-based variant pos
bt = bam_access.open_tumor()
bn = bam_access.open_normal()
def scan(bam, label):
    n_alt = 0; n_m2 = 0
    rows = []
    for a in bam.fetch(chrom, locus0 - 1, locus0 + 1):
        if a.is_secondary or a.is_supplementary or a.is_unmapped: continue
        ref = a.reference_start; qi = 0
        tgt = None; tgt_m2 = None
        for n, op in re.findall(r"(\d+)([MIDNSHP=X])", a.cigarstring):
            n = int(n)
            if op in "M=X":
                if tgt is None and ref <= locus0 < ref + n: tgt = qi + (locus0 - ref)
                if tgt_m2 is None and ref <= locus0 - 2 < ref + n: tgt_m2 = qi + (locus0 - 2 - ref)
                ref += n; qi += n
            elif op in "DN": ref += n
            elif op in "IS": qi += n
        seq = a.query_sequence; q = a.query_qualities
        def g(i): return seq[i] if i is not None and 0 <= i < len(seq) else "-"
        def gq(i): return q[i] if i is not None and 0 <= i < len(q) else -1
        b0, bm2 = g(tgt), g(tgt_m2)
        if tgt is not None:
            if b0 != "C":
                n_alt += 1
                rows.append(f"  LOCUS {a.query_name[:28]} base={b0} BQ={gq(tgt)} MAPQ={a.mapping_quality} strand={'+' if not a.is_reverse else '-'} NM={a.get_tag('NM') if a.has_tag('NM') else '?'} enddist={min(tgt, len(seq)-1-tgt)} start={a.reference_start}")
        if tgt_m2 is not None and bm2 != "C":
            n_m2 += 1
            rows.append(f"  M2   {a.query_name[:28]} base={bm2} BQ={gq(tgt_m2)} MAPQ={a.mapping_quality} strand={'+' if not a.is_reverse else '-'} enddist={min(tgt_m2, len(seq)-1-tgt_m2)} start={a.reference_start}")
    print(f"{label}: non-C at locus={n_alt}, non-C at offset-2={n_m2}")
    for r in rows: print(r)
scan(bt, "TUMOR")
scan(bn, "NORMAL")
