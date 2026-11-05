"""Custom deep-dive at chr12:96869818 C>G for VAR0117 (written in my own run dir)."""
import sys, os, collections, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0117")
import pysam
from bam_access import open_tumor, open_normal

CHROM, POS = "chr12", 96869818
# 0-based index
IDX = POS - 1

def mismatches(read):
    """Return list of (ref_pos, query_base, ref_base, bq) for mismatches vs reference."""
    out = []
    ref = read.get_reference_sequence()
    seq = read.query_sequence
    if seq is None:
        return out
    for qp, rp in read.get_aligned_pairs(matches_only=True, with_seq=True):
        if rp is None or qp is None:
            continue
        qb = seq[qp]
        rb = rp.upper()
        if qb.upper() != rb:
            bq = read.query_qualities[qp] if read.query_qualities else None
            out.append((rp, qb.upper(), rb, bq, qp, len(qb in ("",) and seq or ()) or (qb == seq[-1])))
    return out

def mismatches2(read):
    ref = read.get_reference_sequence()
    seq = read.query_sequence
    out = []
    for triple in read.get_aligned_pairs(matches_only=True, with_seq=True):
        qp, rp = triple[0], triple[1]
        qb, rb = seq[qp].upper(), triple[2].upper()
        if qb != rb:
            bq = read.query_qualities[qp] if read.query_qualities else None
            dist_from_end = min(qp, len(seq) - 1 - qp)
            out.append(dict(rp=rp, qb=qb, rb=rb, bq=bq, qp=qp,
                            dist_end=dist_from_end, read_len=len(seq)))
    return out

def dump(sample, bam):
    print("=" * 70)
    print(f"SAMPLE: {sample}")
    site_reads = []
    for read in bam.fetch(CHROM, IDX - 200, IDX + 200):
        if read.is_unmapped:
            continue
        # does it span the locus?
        rp = read.get_aligned_pairs(matches_only=True, with_seq=False)
        covering = None
        seq = read.query_sequence
        for qp, r in rp:
            if r is not None and r == IDX:
                covering = dict(qp=qp, base=seq[qp].upper(), bq=read.query_qualities[qp])
        if covering is None:
            continue
        site_reads.append(read)
        mm = mismatches2(read)
        print(f"-- {read.query_name[:40]:40s} flag={read.flag:5d} start={read.reference_start+1} "
              f"str='{'+' if not read.is_reverse else '-'}' mapq={read.mapping_quality} "
              f"len={read.reference_length} site_base={covering['base']} bq={covering['bq']} "
              f"qpos={covering['qp']}/{len(seq)-1} distEnd={min(covering['qp'], len(seq)-1-covering['qp'])}")
        print(f"    NM={read.get_tag('NM') if read.has_tag('NM') else '?'} "
              f"dup={read.is_duplicate} mpos={read.next_reference_start+1 if read.next_reference_start>=0 else '?'} "
              f"mrev={read.mate_is_reverse} tlen={read.template_length} supp={read.is_supplementary} sec={read.is_secondary}")
        if mm:
            s = ", ".join(f"{m['rp']}({m['rb']}>{m['qb']},BQ{m['bq']},dEnd{m['dist_end']})" for m in mm)
            print(f"    mismatches[{len(mm)}]: {s}")
        # mate covers locus?
        try:
            mate = bam.mate(read)
        except Exception:
            mate = None
    print(f"total site-spanning reads: {len(site_reads)}")
    return site_reads

t = dump("TUMOR", open_tumor())
n = dump("NORMAL", open_normal())

# fragment / overlap analysis for tumor alt reads
print("=" * 70)
print("TUMOR fragment analysis at site:")
by_frag = collections.defaultdict(list)
for r in t:
    key = (r.query_name, r.is_read1)
    by_frag[r.query_name].append(r)
alts = [r for r in t if r.query_sequence is not None and any(
    r.reference_start <= IDX < r.reference_end and
    r.query_sequence[idx] .upper() == 'G')
    for idx in [None]] if False else None

# simpler: recompute alt list
alts = []
for r in t:
    seq = r.query_sequence
    for qp, rp in r.get_aligned_pairs(matches_only=True):
        if rp == IDX and seq[qp].upper() == 'G':
            alts.append(r)
print(f"alt-supporting tumor reads: {len(alts)}")
for r in alts:
    try:
        mate = open_tumor().mate(r)
        print(f"  alt read {r.query_name} start={r.reference_start+1} rev={r.is_reverse} "
              f"mate_start={mate.reference_start+1 if mate and not mate.is_unmapped else 'unmapped/NA'} "
              f"mate_seq_has_locus={'?' }")
    except Exception as e:
        print(f"  alt read {r.query_name} mate lookup failed: {e}")
frag_starts = collections.Counter((r.template_length, r.next_reference_start) for r in alts)
print(f"alt distinct fragments (tlen,mpos): {dict(frag_starts)}")