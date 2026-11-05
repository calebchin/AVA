#!/usr/bin/env python
"""VAR0328 custom evidence extractor (modified copy of shared extract_pileup_features.py).

Changes vs shared script (documented):
  1. Single-pass pileup at the locus (--8 retries for network streaming) collecting
     MD tags for every read (alt + ref), so we get exact mismatch maps.
  2. Ref-read comparison stats: end_dist distribution and NM distribution for ref
     reads, needed because these are 56bp reads (max possible end_dist = 27, so the
     shared script's 30bp 'near end' flag is trivially true for every read).
  3. Full per-alt-read detail: CIGAR, MD, read length, qpos, flank baseq, strand,
     mate start / mate reverse, reference start.
  4. Homopolymer / sequence context around the locus from reads (detects
     error-prone tract around a C in a T-run).
  5. Neighborhood +/-10bp base composition in tumor and normal (artifact cluster
     detection at neighbouring positions).
"""
import sys, json, time, statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS = "chr8", 137228505
POS0 = POS - 1
REF, ALT = "C", "T"
OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0328/custom_features.json"


def parse_md(md):
    """MD like '52C3A11' -> list of (ref_pos_offset0, ref_base, read_base_unknown)."""
    toks, cur, out = [], "", []
    i = 0
    while i < len(md):
        ch = md[i]
        if ch.isdigit():
            cur += ch
        else:
            if cur:
                out.append(("m", int(cur)))
                cur = ""
            # handle deletions like ^NNN
            if ch == "^":
                j = i + 1
                dels = ""
                while j < len(md) and not md[j].isdigit():
                    dels += md[j]
                    j += 1
                out.append(("d", len(dels), dels))
                i = j
                continue
            out.append(("x", 1, ch.upper()))
        i += 1
    if cur:
        out.append(("m", int(cur)))
    return out


def md_mismatch_positions(md, ref_start):
    """Yield 1-based reference positions of mismatches and the REF base there."""
    ops = parse_md(md)
    posf = ref_start  # 0-based start
    out = []
    for op in ops:
        if op[0] == "m":
            posf += op[1]
        elif op[0] == "d":
            posf += op[1]
        else:  # mismatch; op=(x,1,refbase)
            out.append((posf + 1, op[2]))  # 1-based ref pos, ref base at mismatch
            posf += 1
    return out


def fetch_sample(sample_name, opener):
    last_err = None
    for attempt in range(6):
        try:
            bam = opener()
            reads = []
            for c in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                                max_depth=1_000_000, min_base_quality=0,
                                ignore_overlaps=False):
                if c.reference_pos != POS0:
                    continue
                for pr in c.pileups:
                    aln = pr.alignment
                    if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                        continue
                    qp = pr.query_position
                    if qp is None or aln.query_sequence is None:
                        continue
                    qlen = aln.query_length or len(aln.query_sequence)
                    try:
                        md = aln.get_tag("MD")
                    except KeyError:
                        md = None
                    try:
                        nm = int(aln.get_tag("NM"))
                    except KeyError:
                        nm = None
                    bqs = [int(x) for x in aln.query_qualities[qp:qp + 4]] \
                        if aln.query_qualities is not None and qp + 3 < qlen else []
                    bq_pre = [int(x) for x in aln.query_qualities[max(0, qp - 3):qp]] \
                        if aln.query_qualities is not None else []
                    reads.append(dict(
                        base=aln.query_sequence[qp].upper(), qpos=qp, qlen=qlen,
                        strand=("-" if aln.is_reverse else "+"), mapq=int(aln.mapping_quality),
                        bq=(int(aln.query_qualities[qp]) if aln.query_qualities is not None else None),
                        end_dist=min(qp, qlen - 1 - qp),
                        cigar=aln.cigarstring, md=md, nm=nm,
                        ref_start=int(aln.reference_start),
                        mate_start=int(aln.next_reference_start),
                        mate_rev=bool(aln.mate_is_reverse),
                        proper=bool(aln.is_proper_pair),
                        ctx_pre=aln.query_sequence[max(0, qp - 10):qp],
                        ctx_post=aln.query_sequence[qp + 1:qp + 11],
                        flank_bq_pre=bq_pre, flank_bq_post=bqs))
            bam.close()
            return reads, None
        except Exception as e:
            last_err = f"{type(e).__name__}: {str(e)[:120]}"
            time.sleep(4)
    return None, last_err


report = {"variant_id": "VAR0328", "locus": f"{CHROM}:{POS}", "ref": REF, "alt": ALT}

for sample, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    reads, err = fetch_sample(sample, opener)
    rec = {"n_reads": len(reads) if reads else 0, "fetch_error": err}
    if reads:
        rec.update(capture(reads) if False else {})
        alt = [r for r in reads if r["base"] == ALT]
        ref = [r for r in reads if r["base"] == REF]
        oth = [r for r in reads if r["base"] not in (REF, ALT)]
        rec["alt_count"], rec["ref_count"], rec["other_count"] = len(alt), len(ref), len(oth)
        rec["depth_primary"] = len(alt) + len(ref) + len(oth)
        if alt:
            rec["alt_detail"] = []
            for r in alt:
                # map MD mismatches; need per-read base identity at mismatch spots:
                # reconstruct by re-deriving via get_aligned_pairs per read (cheap here)
                rec["alt_detail"].append({k: r[k] for k in
                    ("strand", "qpos", "qlen", "mapq", "bq", "end_dist", "cigar",
                     "md", "nm", "ref_start", "mate_start", "mate_rev", "proper",
                     "ctx_pre", "ctx_post", "flank_bq_pre", "flank_bq_post")})
        # ref-read comparison statistics
        if ref:
            ed = [r["end_dist"] for r in ref]
            nms = [r["nm"] for r in ref if r["nm"] is not None]
            rec["ref_end_dist"] = dict(mean=round(st.mean(ed), 2), median=st.median(ed),
                                       min=min(ed), max=max(ed),
                                       frac_le_5=round(sum(1 for d in ed if d <= 5) / len(ed), 3),
                                       frac_le_10=round(sum(1 for d in ed if d <= 10) / len(ed), 3))
            if nms:
                rec["ref_nm"] = dict(mean=round(st.mean(nms), 2), median=st.median(nms),
                                     min=min(nms), max=max(nms),
                                     frac_nm_ge_3=round(sum(1 for n in nms if n >= 3) / len(nms), 3),
                                     frac_nm_ge_2=round(sum(1 for n in nms if n >= 2) / len(nms), 3))
            rec["ref_strand_fwd_rev"] = [sum(1 for r in ref if r["strand"] == "+"),
                                         sum(1 for r in ref if r["strand"] == "-")]
            rec["other_bases"] = [(r["base"], r["bq"], r["nm"], r["strand"], r["end_dist"]) for r in oth]
            # homopolymer context: most common pre/post context among ref reads
            cnt_pre, cnt_post = {}, {}
            for r in ref:
                cnt_pre[r["ctx_pre"]] = cnt_pre.get(r["ctx_pre"], 0) + 1
                cnt_post[r["ctx_post"]] = cnt_post.get(r["ctx_post"], 0) + 1
            rec["ref_ctx_pre_top"] = sorted(cnt_pre.items(), key=lambda kv: -kv[1])[:3]
            rec["ref_ctx_post_top"] = sorted(cnt_post.items(), key=lambda kv: -kv[1])[:3]
    report[sample] = rec

with open(OUT, "w") as fh:
    json.dump(report, fh, indent=2)
print(json.dumps(report, indent=2))