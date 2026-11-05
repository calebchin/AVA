"""Custom extra-feature extractor for VAR0248 chr7:62348498 C>T (my working copy).

Extra features on top of the shared report:
  1. window scan +/-50bp using per-offset CONSENSUS base: per-offset mismatch counts
     (is there a nearby mismatch hotspot / adjacent variant / read-through artifact?)
  2. per-alt-read detail: read length, distance to nearest end, alt BQ vs that
     read's median BQ, NM tags
  3. alt-read grouping by (reference_start, strand) -> largest same-start/strand group
  4. retry wrapper tolerant of transient truncation on the remote BAM stream
"""
import sys
import json
import time
from collections import Counter
from statistics import median

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import pysam  # noqa: E402
from bam_access import open_tumor, open_normal  # noqa: E402

CHROM, POS, REF, ALT = "chr7", 62348498, "C", "T"
P0 = POS - 1
OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0248/evidence.json"
W = 50


def collect(sam):
    """Read the +/-50bp window once; retry whole region on transient stream error."""
    reads = []
    for attempt in range(5):
        try:
            reads = [r for r in sam.fetch(CHROM, P0 - W, P0 + W)
                     if not r.is_unmapped and not r.is_duplicate
                     and not r.is_secondary and not r.is_supplementary]
            return reads
        except (OSError, ValueError) as e:
            time.sleep(3)
            if attempt == 4:
                raise
            try:
                sam.close()
            except Exception:
                pass
            sam = (open_tumor() if sam is TUMOR else open_normal())
    return reads


TUMOR = None  # set at call time so collect() knows which to reopen


def scan(name, sam):
    global TUMOR
    reads = collect(sam)
    alt_read_detail = []
    frag = Counter()
    base_by_off = {}
    for r in reads:
        seq, qual = r.query_sequence, r.query_qualities
        if seq is None:
            continue
        pairs = [(qp, rp) for qp, rp in r.get_aligned_pairs(matches_only=True) if qp is not None]
        qpos = {rp: qp for qp, rp in pairs}
        at_site = qpos.get(P0, None)
        if at_site is not None and seq[at_site] == ALT:
            bq = qual[at_site]
            read_len = r.infer_read_length() or r.query_alignment_end
            end_dist = min(P0 - r.reference_start, (r.reference_end - 1) - P0)
            med_bq = float(median(list(qual)))
            alt_read_detail.append({
                "qname": r.query_name,
                "read_len": read_len,
                "end_dist": end_dist,
                "end_dist_frac": round(end_dist / max(read_len, 1), 3),
                "bq_alt": int(bq),
                "read_median_bq": med_bq,
                "bq_delta": int(bq - med_bq),
                "mapq": r.mapping_quality,
                "nm": r.get_tag("NM") if r.has_tag("NM") else None,
                "ref_start": r.reference_start + 1,
                "strand": "-" if r.is_reverse else "+",
            })
            frag[(r.reference_start, r.is_reverse)] += 1
        for q, rp in pairs:
            off = rp - P0
            if -W <= off <= W:
                try:
                    base_by_off.setdefault(off, Counter())[seq[q]] += 1
                except IndexError:
                    pass
    window = {}
    for off in range(-W, W + 1):
        c = base_by_off.get(off)
        if not c:
            continue
        cons, cons_n = c.most_common(1)[0]
        tot = sum(c.values())
        mism = tot - cons_n
        if mism or off == 0:
            window[off] = {"consensus": cons, "n": tot, "mismatch_reads": mism,
                           "mismatch_by_base": dict(c),
                           "pct_mismatch": round(mism / tot, 3)}
    return {
        "sample": name,
        "window_mismatch_scan": window,
        "alt_read_detail_n": len(alt_read_detail),
        "alt_read_detail": alt_read_detail,
        "alt_start_strand_groups": [[k[0], bool(k[1]), v] for k, v in frag.most_common()],
        "max_alt_group": max(frag.values()) if frag else 0,
    }


def run_sample(name, opener):
    global TUMOR
    TUMOR = None
    sam = None
    for attempt in range(4):
        try:
            if sam is None:
                sam = opener()
                TUMOR = sam if name == "tumor" else None
            return scan(name, sam)
        except (OSError, ValueError):
            try:
                sam.close()
            except Exception:
                pass
            if attempt == 3:
                raise
            time.sleep(5)
            sam = None
    raise RuntimeError("unreachable")


out = {"tumor": run_sample("tumor", open_tumor),
       "normal": run_sample("normal", open_normal)}

with open(OUT) as f:
    ev = json.load(f)
ev["extra_features"] = out
with open(OUT, "w") as f:
    json.dump(ev, f, indent=2)

for s in ("tumor", "normal"):
    o = out[s]
    print(f"== {s} ==")
    for off, w in sorted(o["window_mismatch_scan"].items(), key=lambda kv: int(kv[0])):
        print(f"  off {off:+d}: n={w['n']} mism={w['mismatch_reads']} cons={w['consensus']} bases={w['mismatch_by_base']}")
    print("max alt group (start,strand):", o["max_alt_group"])
    n_nm_ge2 = sum(1 for d in o["alt_read_detail"] if (d["nm"] or 0) >= 2)
    print(f"alt reads with NM>=2: {n_nm_ge2}/{o['alt_read_detail_n']}")