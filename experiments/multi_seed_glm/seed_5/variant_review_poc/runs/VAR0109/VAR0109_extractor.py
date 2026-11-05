"""VAR0109 supplementary extractor (my copy; shared script untouched).

Extra features computed here, appended to evidence.json under "extra":
  1. Local sequence context +/-15 bp around the locus (modal base per column)
     to look for homopolymers / low complexity that seed misalignment artifacts.
  2. Non-modal base burden across a +/-20 bp window (local error clusters /
     neighboring variants).
  3. NM histogram of reads covering the locus (is the locus generally noisy?).
  4. Per-alt-read detail incl. NM, MQ, strand, fragment start.
"""
import json
import sys
import collections

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import pysam  # noqa: E402,F401
from bam_access import open_tumor, open_normal  # noqa: E402

CHROM, POS0, REF, ALT = "chr20", 57627348 - 1, "G", "A"
OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0109/evidence.json"
FLANK = 15
WINDOW = 20


def run2(sample_open, name):
    bam = sample_open()
    lo, hi = POS0 - WINDOW, POS0 + WINDOW
    ctx = collections.defaultdict(list)
    ref_nms = []
    ref_cover = 0
    alt_reads_detail = []
    for read in bam.fetch(CHROM, lo, hi + 1):
        if read.is_unmapped or read.is_duplicate or read.is_secondary or read.is_supplementary:
            continue
        qs = read.query_sequence
        qqual = read.query_qualities
        rp = read.reference_start
        qp = 0
        base_at_locus = None
        for op, ln in (read.cigartuples or []):
            if op in (0, 7, 8):
                for k in range(ln):
                    r = rp + k
                    if lo <= r <= hi:
                        ctx[r].append((qs[qp + k].upper(), qqual[qp + k]))
                    if r == POS0:
                        base_at_locus = qs[qp + k].upper()
                rp += ln
                qp += ln
            elif op == 1:
                qp += ln
            elif op in (2, 3):
                rp += ln
            elif op == 4:
                qp += ln
        nm = read.get_tag("NM") if read.has_tag("NM") else None
        if base_at_locus == ALT:
            alt_reads_detail.append({
                "qname": read.query_name,
                "strand": "-" if read.is_reverse else "+",
                "nm": nm,
                "mapq": read.mapping_quality,
                "frag_start": read.reference_start,
            })
        elif base_at_locus is not None:
            ref_cover += 1
            if nm is not None:
                ref_nms.append(nm)
    win_nonmodal = {}
    win_total = 0
    for r in range(lo, hi + 1):
        if r == POS0:
            continue
        cols = ctx.get(r)
        if not cols:
            continue
        c = collections.Counter(b for b, _ in cols)
        modal, _ = c.most_common(1)[0]
        non = sum(1 for b, _ in cols if b != modal)
        if non:
            win_nonmodal[{"+1": r + 1}.get(str(r), str(r + 1))] = {"n": len(cols), "nonmodal": non, "counts": dict(c)}
            win_total += non
    seq_ctx = []
    for r in range(POS0 - FLANK, POS0 + FLANK + 1):
        cols = ctx.get(r)
        if cols:
            c = collections.Counter(b for b, _ in cols)
            seq_ctx.append(c.most_common(1)[0][0])
        else:
            seq_ctx.append("N")
    bam.close()
    return {
        "sample": name,
        "context_minus15_to_plus15": "".join(seq_ctx),
        "window_pos1_nonmodal": win_total,
        "window_nonmodal_detail": win_nonmodal,
        "ref_read_count_at_locus": ref_cover,
        "ref_nm_histogram": {str(k): v for k, v in sorted(collections.Counter(ref_nms).items())},
        "alt_reads_detail": alt_reads_detail,
    }


extra = {"tumor": run2(open_tumor, "tumor"), "normal": run2(open_normal, "normal")}

with open(OUT) as f:
    ev = json.load(f)
ev["extra"] = extra
with open(OUT, "w") as f:
    json.dump(ev, f, indent=2)
print(json.dumps({"tumor": extra["tumor"], "normal_nm": extra["normal"]["ref_nm_histogram"],
                  "normal_ctx": extra["normal"]["context_minus15_to_plus15"]}, indent=2))