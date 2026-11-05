import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal
import pysam

REF = "C"
ALT = "G"
POS = 164755096          # 1-based
IDX = POS - 1            # 0-based

for name, handle in (("TUMOR", open_tumor()), ("NORMAL", open_normal())):
    print("=" * 20, name, "=" * 20)
    rows = []
    for r in handle.fetch("chr4", IDX - 60, IDX + 60):
        if r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_unmapped:
            continue
        seq = r.query_sequence
        if seq is None or r.query_qualities is None:
            continue
        refp = r.get_reference_positions()
        if not refp or IDX < refp[0] or IDX > refp[-1]:
            continue
        i = refp.index(IDX)
        base = seq[i]
        bq = r.query_qualities[i]
        end_dist = min(i, len(seq) - 1 - i)
        rows.append(dict(
            qname=r.query_name, flag=r.flag, strand="-" if r.is_reverse else "+",
            start=r.reference_start, end=r.reference_end, cigar=r.cigarstring,
            base=base, bq=bq, mapq=r.mapping_quality, end_dist=end_dist,
            read_len=len(seq), mate_start=r.next_reference_start,
            tlen=r.template_length, nm=r.get_tag("NM") if r.has_tag("NM") else None,
            mq_tags=(r.get_tag("MQ") if r.has_tag("MQ") else None),
        ))
        if base == ALT:
            d = rows[-1]
            print(f"ALT {d['qname']} start={d['start']} mate={d['mate_start']} tlen={d['tlen']} "
                  f"strand={d['strand']} bq={d['bq']} mapq={d['mapq']} end_dist={d['end_dist']}/{d['read_len']} "
                  f"nm={d['nm']} cigar={d['cigar']}")
    alt_rows = [x for x in rows if x["base"] == ALT]
    ref_rows = [x for x in rows if x["base"] == REF]
    from collections import Counter
    print("counts: alt=%d ref=%d alt_starts=%s" % (
        len(alt_rows), len(ref_rows), sorted(Counter((x["start"], x["strand"]) for x in alt_rows).items())))
    print("ref_starts spread:", sorted(set(x["start"] for x in ref_rows))[:5], "...n=", len(set(x["start"] for x in ref_rows)))
    # neighboring position context: alt base at 3bp window in this sample
    win = {}
    for r in handle.fetch("chr4", IDX - 3, IDX + 4):
        if r.is_duplicate or r.is_secondary or r.is_supplementary or r.is_unmapped:
            continue
        seq = r.query_sequence
        refp = r.get_reference_positions()
        if not refp:
            continue
        for k, p in enumerate(refp):
            if IDX - 3 <= p <= IDX + 3:
                win.setdefault(p, Counter())[seq[k]] += 1
    for p in sorted(win):
        tag = " <== variant" if p == IDX else ""
        print(f"  {p}: {dict(win[p])}{tag}")