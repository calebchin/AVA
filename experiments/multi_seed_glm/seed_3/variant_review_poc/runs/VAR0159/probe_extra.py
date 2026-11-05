import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

POS = 188956628 - 1  # 0-based
REF, ALT = 'G', 'T'
WIN = 40

def fetch_aln(fh, chrom="chr3", start=POS-WIN, end=POS+WIN):
    return list(fh.fetch("chr3", start, end))

for name, fh in (("TUMOR", open_tumor()), ("NORMAL", open_normal())):
    reads = fetch_aln(fh)
    print("=====", name, "window", POS-WIN+1, "-", POS+WIN+1, "(1-based) reads:", len(reads), "=====")
    # mismatch profile per read
    alt_reads, ref_reads = [], []
    for r in reads:
        if r.is_unmapped or r.mapping_quality == 0:
            continue
        seq = r.query_sequence
        if seq is None:
            continue
        # find base at locus
        bp = r.get_reference_positions()
        if POS not in bp:
            idx = bp.index(POS) if POS in bp else None
        else:
            idx = bp.index(POS)
        if idx is None:
            continue
        base = seq[idx]
        qv = r.query_qualities[idx]
        # collect all mismatches within window for this read
        mm = []
        for qpos, rpos in r.get_aligned_pairs(matches_only=False):
            if rpos is None or qpos is None:
                continue
            if abs(rpos - POS) <= WIN:
                if rpos == POS:
                    continue
                rb = r.query_sequence[qpos] if r.query_sequence else None
                mm.append((rpos - POS, rb, r.query_qualities[qpos]))
        # exclude indel-adjacent confusions via aligned_pairs: pairs inside deletions have qpos None already
        real_mm = [m for m in mm if m[2] is not None]
        rec = dict(qname=r.query_name, flag=r.flag, fwd=r.is_reverse, mapq=r.mapping_quality,
                   bq=qv, base=base, nm=r.get_tag("NM") if r.has_tag("NM") else None,
                   start=r.reference_start, mate_off=(r.next_reference_start - r.reference_start),
                   other_mm=[m for m in real_mm if m[1] != REF])
        if base == ALT:
            alt_reads.append(rec)
        elif base == REF:
            ref_reads.append(rec)
    print(name, "alt reads:", len(alt_reads), "ref reads:", len(ref_reads))
    for rec in alt_reads:
        print("  ALT-READ", rec)
    # alt-like counts per strand among ref reads for context
    c = collections.Counter((r["base"]) for r in reads if not r.is_unmapped and r.mapping_quality > 0 and r.query_sequence and r.reference_end and r.reference_start <= POS < r.reference_end)
    print(name, "base counter at locus:", dict(c))
    # mismatch context: all non-ref mismatches near locus across window, per position
    col = collections.defaultdict(list)
    for r in reads:
        if r.is_unmapped or r.mapping_quality == 0 or r.query_sequence is None:
            continue
        for k, rpos in enumerate(r.get_reference_positions()):
            if rpos is None:
                continue
            if abs(rpos - POS) <= 15 and rpos != POS:
                col[rpos].append((r.query_sequence[k], r.query_qualities[k], r.is_reverse, r.qname, r.reference_start))
    print(name, "mismatch columns near locus (relpos, base, bqs>=20 count, strands, distinct starts):")
    for rpos in sorted(col):
        entries = [e for e in col[rpos] if e[1] is not None and e[1] >= 20 and e[0] != "N"]
        # note: cannot know ref base here without reference; just report any frequent alt-ish pattern
        if entries:
            b = collections.Counter(e[0] for e in entries)
            # report only positions with >=3 reads agreeing on a non-majority base
            if b and max(b.values()) >= 3:
                starts = set(e[4] for e in entries)
                fwd = sum(1 for e in entries if not e[2])
                print(f"   rel={rpos-POS:+d} bases={dict(b)} fwd={fwd} rev={len(entries)-fwd} distinct_starts={len(starts)}")