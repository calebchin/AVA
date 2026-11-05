import sys, os, json, collections, statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

CHROM, POS0, REF, ALT = "chr7", 12010615 - 1, "G", "A"
FLANK = 15

def window_counts(bam, name):
    # per-column non-ref allele counts across window, ignoring flags entirely (nofilter view done manually)
    res = []
    for col in bam.pileup(CHROM, POS0 - FLANK, POS0 + FLANK + 1, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        cnt = collections.Counter()
        bq_by = collections.defaultdict(list)
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate:
                continue
            q = pr.query_position
            if q is None or aln.query_sequence is None:
                continue
            b = aln.query_sequence[q].upper()
            cnt[b] += 1
            if b != "N":
                bq_by[b].append(int(aln.query_qualities[q]) if aln.query_qualities else None)
        res.append((col.reference_pos + 1, dict(cnt), {k: [x for x in v if x is not None] for k, v in bq_by.items()}))
    return res

def alt_read_details(bam, name):
    out = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary:
                continue
            q = pr.query_position
            if q is None or aln.query_sequence is None:
                continue
            b = aln.query_sequence[q].upper()
            if b != ALT:
                continue
            qlen = aln.query_length or len(aln.query_sequence)
            try:
                mate_start = aln.mate_reference_start
            except Exception:
                mate_start = None
            out.append(dict(
                name=name, qname=aln.query_name, read_len=qlen, qpos=q,
                frac=round(q / max(1, qlen - 1), 3), bq=int(aln.query_qualities[q]),
                mapq=int(aln.mapping_quality), is_rev=aln.is_reverse, is_dup=aln.is_duplicate,
                ref_start=aln.reference_start + 1, ref_end=aln.reference_end,
                mate_start=mate_start, mate_rev=aln.mate_is_reverse,
                insert=aln.template_length, cigar=aln.cigarstring,
                nm=aln.get_tag("NM") if aln.has_tag("NM") else None,
                context=aln.query_sequence[max(0, q - 5):q + 6],
                mq_read_len=len(aln.query_qualities) if aln.query_qualities else None,
            ))
    return out

for label, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    det = alt_read_details(bam, label)
    print("=" * 20, label, "ALT READ DETAILS")
    for d in det:
        print(json.dumps(d))
    wins = window_counts(bam, label)
    print("=" * 20, label, "WINDOW NON-REF SUMMARY (pos>5% count)")
    for pos, cnt, bqs in wins:
        tot = sum(cnt.values())
        for b, c in cnt.items():
            if pos == POS0 + 1 and b == ALT:
                continue
            if b not in ("N",) and c > 0 and (c / tot) > 0.02 and not (pos == POS0 + 1 and b == REF):
                print(f"pos={pos} base={b} count={c} total={tot} frac={c/tot:.3f} bqs={sorted(bqs.get(b, [])[:20])}")
    bam.close()