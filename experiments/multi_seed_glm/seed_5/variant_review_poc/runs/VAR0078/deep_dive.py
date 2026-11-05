"""Custom deep-dive for VAR0078 chr15:75482456 T>A (read-level only)."""
import os, sys, statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access
import pysam

POS1 = 75482456
POS0 = POS1 - 1
CHROM = "chr15"
REF, ALT = "T", "A"

def mm_sites(aln, qpos):
    """List (ref_pos, ref_base, read_base) mismatches vs reference for a read."""
    out = []
    if aln.query_sequence is None:
        return out
    for cp in aln.get_aligned_pairs(matches_only=True):
        rp, qp = cp
        rbase = None
        try:
            rbase = aln.reference_sequence  # may be None
        except Exception:
            pass
        qb = aln.query_sequence[qp].upper()
        if rbase is not None:
            rb = rbase[0].upper() if isinstance(rbase, str) else None
        out.append((rp, qb))
    return out

def detail(bam, label):
    print(f"\n===== {label} =====")
    alt_reads, ref_reads = [], []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            a = pr.alignment
            if a.is_duplicate or a.is_secondary or a.is_supplementary or a.is_qcfail:
                continue
            qpos = pr.query_position
            if qpos is None or a.query_sequence is None:
                continue
            base = a.query_sequence[qpos].upper()
            bq = int(a.query_qualities[qpos]) if a.query_qualities is not None else None
            rec = dict(name=a.query_name, base=base, bq=bq, mapq=int(a.mapping_quality),
                       rev=a.is_reverse, qpos=qpos, qlen=a.query_length or len(a.query_sequence),
                       start=int(a.reference_start), end=int(a.reference_end),
                       rnext=a.next_reference_start, pnext=a.next_reference_id,
                       mate_rev=a.mate_is_reverse, tlen=a.template_length,
                       cig=[(op, l) for op, l in (a.cigartuples or [])])
            try:
                rec["nm"] = int(a.get_tag("NM"))
            except KeyError:
                rec["nm"] = None
            # mismatches vs reference sequence
            mism = []
            try:
                refseq = bam.get_reference_sequence(CHROM) if hasattr(bam, "get_reference_sequence") else None
            except Exception:
                refseq = None
            for cp in a.get_aligned_pairs(matches_only=True):
                rp, qp = cp
                if rp is None or qp is None or qp >= len(a.query_sequence):
                    continue
                qb = a.query_sequence[qp].upper()
                if refseq is not None and rp - int(a.reference_start) >= 0:
                    # refseq from bam header may be full chrom; index directly
                    try:
                        rb = refseq[rp].upper()
                    except Exception:
                        rb = None
                    if rb and rb != qb and qb != "N":
                        mism.append((rp, rb, qb))
            rec["mismatches"] = mism
            (alt_reads if base == ALT else ref_reads).append(rec)
    return alt_reads, ref_reads

for label, bam in (("TUMOR", bam_access.open_tumor()), ("NORMAL", bam_access.open_normal())):
    for attempt in range(4):
        try:
            alt_reads, ref_reads = detail(bam, label)
            break
        except Exception as e:
            print(f"  [retry {attempt}] {label}: {e}")
            import time; time.sleep(3)
    print(f"alt reads: {len(alt_reads)}, ref reads: {len(ref_reads)}")
    for r in alt_reads:
        print(f"  ALT {r['name']} base={r['base']} bq={r['bq']} mapq={r['mapq']} rev={r['rev']} nm={r.get('nm')} "
              f"qpos={r['qpos']}/{r['qlen']} start={r['start']} end={r['end']} "
              f"mate={r['rnext']}@{r['pnext']} tlen={r['tlen']} cig={r['cig']}")
        print(f"      mismatches(n={len(r['mismatches'])}): {r['mismatches']}")
    ref_mism = [r["nm"] for r in ref_reads if r.get("nm") is not None]
    print(f"ref NM: median={st.median(ref_mism) if ref_mism else None} "
          f"mean={round(st.mean(ref_mism),2) if ref_mism else None} max={max(ref_mism) if ref_mism else None} "
          f"n_gt0={sum(1 for m in ref_mism if m>0)}/{len(ref_mism)}")
    print("alt NM list:", [r.get("nm") for r in alt_reads])
    print("alt read names:", [r["name"] for r in alt_reads])