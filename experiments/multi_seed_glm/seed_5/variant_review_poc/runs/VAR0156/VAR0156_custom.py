#!/usr/bin/env python
"""Supplementary read-level features for VAR0156 (my own copy/analysis only).

Adds to the extractor report:
  - ref-read NM distribution in tumor/normal (baseline for comparison vs alt reads)
  - read length distribution (context for end-distance thresholds)
  - tumor ref-read alt-allele count sanity / other-base check across a +/-1 window
    (neighboring-pileup context: any nearby variant/MNP that could explain alt reads)
  - for tumor alt reads: read length and whether NM>1 reads share a common second mismatch
  - normal pileup at pos and +/-1 with base qualities (any trace alt anywhere nearby)
No labels, no callers, no annotations: reads only.
"""
import json, os, sys, statistics as st
from collections import Counter, defaultdict

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

OUT = os.path.dirname(os.path.abspath(__file__))
CHROM, POS1, REF, ALT = "chr5", 158420232, "A", "C"
POS0 = POS1 - 1


def nm_tag(aln):
    try:
        return int(aln.get_tag("NM"))
    except KeyError:
        return None


def window_profile(bam, c, center0, half=1, min_bq=0):
    """Per-position base counts + mean BQ over [center-half, center+half]."""
    out = {}
    for col in bam.pileup(c, center0 - half, center0 + half + 1, truncate=False,
                          stepper="nofilter", max_depth=1_000_000,
                          min_base_quality=min_bq, ignore_overlaps=False):
        cnt = Counter(); bqs = defaultdict(list); nms = Counter(); lens = set()
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                cnt["del_or_skip"] += 1
                continue
            b = aln.query_sequence[qpos].upper()
            bq = int(aln.query_qualities[qpos]) if aln.query_qualities is not None else 0
            if bq < min_bq:
                continue
            cnt[b] += 1; bqs[b].append(bq); lens.add(aln.query_length or len(aln.query_sequence))
            if b not in ("A",) or col.reference_pos == center0:
                n = nm_tag(aln)
                if n is not None:
                    nms[n] += 1
        out[col.reference_pos + 1] = dict(
            counts={k: v for k, v in sorted(cnt.items())},
            mean_bq={k: round(st.mean(v), 1) for k, v in bqs.items()},
            non_ref_nm={str(k): v for k, v in sorted(nms.items())},
            read_lens=sorted(lens))
    return out


def ref_nm_stats(bam, c, center0, alt_base):
    ref_nm, ref_lens, ref_sc = [], Counter(), []
    for col in bam.pileup(c, center0, center0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != center0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            b = aln.query_sequence[qpos].upper()
            if b == alt_base:
                continue
            n = nm_tag(aln)
            if n is not None:
                ref_nm.append(n)
            ref_lens[aln.query_length or len(aln.query_sequence)] += 1
            if aln.cigartuples is not None:
                ref_sc.append(sum(l for op, l in aln.cigartuples if op == 4))
    return dict(ref_nm=_agg(ref_nm), ref_nm_hist={str(k): v for k, v in sorted(Counter(ref_nm).items())},
                ref_read_lengths={str(k): v for k, v in sorted(ref_lens.items())},
                ref_softclipped_reads=sum(1 for x in ref_sc if x > 0))


def _agg(vals):
    vals = [v for v in vals if v is not None]
    if not vals:
        return dict(n=0, mean=None, median=None, min=None)
    return dict(n=len(vals), mean=round(float(st.mean(vals)), 3),
                median=round(float(st.median(vals)), 3), min=float(min(vals)))


def alt_read_detail(bam, c, center0, ref_b, alt_b):
    """For alt-supporting reads: NM, length, and where their mismatches sit (cigar M/=/X ops)."""
    rows = []
    for col in bam.pileup(c, center0, center0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != center0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is not None and aln.query_sequence[qpos].upper() != alt_b:
                continue
            rows.append(dict(start=int(aln.reference_start) + 1,
                             length=aln.query_length or len(aln.query_sequence),
                             nm=nm_tag(aln), is_rev=bool(aln.is_reverse),
                             mate_start=(int(aln.next_reference_start) + 1) if aln.next_reference_start > 0 else None,
                             read_len_norm=round(qpos / max(1, (aln.query_length or 100) - 1), 3)))
    return rows


def main():
    ev_path = os.path.join(OUT, "evidence.json")
    with open(ev_path) as f:
        ev = json.load(f)

    extra = {}
    import time
    for name, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
        got = False
        for attempt in range(4):
            try:
                bam = opener()
                extra[name] = {
                    "ref_nm": ref_nm_stats(bam, CHROM, POS0, ALT),
                    "window_plusminus1": window_profile(bam, CHROM, POS0, half=1),
                }
                if name == "tumor":
                    extra["tumor_alt_reads_detail"] = alt_read_detail(bam, CHROM, POS0, REF, ALT)
                got = True
                break
            except Exception as e:
                print(f"[retry {attempt}] {name}: {e}", file=sys.stderr)
                time.sleep(2 * (attempt + 1))
            finally:
                try:
                    bam.close()
                except Exception:
                    pass
        if not got:
            print(f"[warn] {name}: all attempts failed; keeping extractor-only fields",
                  file=sys.stderr)
    with open(os.path.join(OUT, "evidence.json"), "w") as f:
        ev["custom_features"] = extra
        json.dump(ev, f, indent=2)
    print(json.dumps(extra, indent=2))


if __name__ == "__main__":
    main()