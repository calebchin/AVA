#!/usr/bin/env python
"""VAR0097 modified extractor (copy of shared extract_pileup_features.py).

CHANGES vs the shared script (all additive; core definitions untouched):
  1. Also profiles REF reads (end_dist, NM, softclip, read-length, strand) so the
     alt-read signatures can be compared against the region baseline.
  2. Reads a WINDOW of +/-45 bp: per-read mismatch positions (query-relative and
     reference-relative) from CIGAR M/X/= ops + query comparison vs ref base at each
     column; counts of mismatches in windows around the candidate site; nearby
     indel/skip events.
  3. Per-alt-read extra fields: read length, position of alt base as fraction along
     read, read1/read2 flag, mate start, and whether read carries nearby indels.
  4. Read-length stats and the fraction of alt reads that are read1 vs read2
     (orientation/strand of sequencing), plus mate overlap context.
  5. Context base composition around the site from ref reads (homopolymer check),
     and the consensus base call per column over +/-10 bp to spot adjacent
     recurrent mismatches (would indicate misalignment/local error, not an SNV).
Outputs JSON to --out; prints a compact summary.
"""
import argparse, json, os, sys, statistics as st
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

POS1 = 21636437
FLANK = 45


def agg(vals):
    vals = [v for v in vals if v is not None]
    if not vals:
        return dict(n=0, mean=None, median=None, min=None, max=None)
    return dict(n=len(vals), mean=round(float(st.mean(vals)), 3),
                median=round(float(st.median(vals)), 3),
                min=float(min(vals)), max=float(max(vals)))


def softclip_len(aln):
    if aln.cigartuples is None:
        return 0
    return sum(l for op, l in aln.cigartuples if op == 4)


def fetch_reads(bam):
    """Fetch reads overlapping the window; return list of dicts with query seq/qual/CIGAR."""
    pos0 = POS1 - 1
    out = []
    for aln in bam.fetch(bam.references[0] if False else "chr19", pos0 - FLANK, pos0 + FLANK + 1):
        if aln.is_secondary or aln.is_supplementary:
            continue
        seq = aln.query_sequence
        qual = aln.query_qualities
        pairs = aln.get_aligned_pairs(matches_only=False, with_seq=False)
        # get_aligned_pairs yields (query_pos, ref_pos); map ref pos -> query index
        ref2q = {}
        for q, r in pairs:
            if r is not None and q is not None:
                ref2q[r] = q
        out.append(dict(
            name=aln.query_name, is_rev=aln.is_reverse, mapq=int(aln.mapping_quality),
            dup=aln.is_duplicate, qcfail=aln.is_qcfail,
            ref_start=int(aln.reference_start), ref_end=int(aln.reference_end or 0),
            read1=aln.is_read1, read2=aln.is_read2,
            seq=seq, qual=qual, ref2q=ref2q,
            ref_end_flag=(aln.reference_end is None),
            cigartuples=aln.cigartuples, nm=aln.get_tag("NM") if aln.has_tag("NM") else None,
            softclip=softclip_len(aln), proper_pair=aln.is_proper_pair,
            mate_start=int(aln.next_reference_start),
            insert_size=int(aln.template_length or 0),
        ))
    return out


def refbase_track(bam):
    """Build a consensus per column over the window from non-dup primary reads (any base)."""
    pos0 = POS1 - 1
    cols = {}
    for col in bam.pileup("chr19", pos0 - FLANK, pos0 + FLANK + 1, truncate=False,
                          stepper="nofilter", max_depth=1_000_000, min_base_quality=0,
                          ignore_overlaps=True):
        p = col.reference_pos
        bases = []
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
                continue
            if pr.query_position is not None and aln.query_sequence is not None:
                bases.append((aln.query_sequence[pr.query_position].upper(),
                              int(aln.query_qualities[pr.query_position]) if aln.query_qualities is not None else 0))
        cnt = {}
        for b, _ in bases:
            cnt[b] = cnt.get(b, 0) + 1
        tot = sum(v for k, v in cnt.items() if k in "ACGT")
        top = max(((v, k) for k, v in cnt.items() if k in "ACGT"), default=(0, None))
        cols[p] = dict(pos=p + 1, tot=tot, cons=top[1], cons_frac=round(top[0] / tot, 3) if tot else None,
                       alt_frac=round(cnt.get("A", 0) / tot, 3) if (tot and POS1 == p + 1) else None,
                       counts={k: v for k, v in cnt.items() if k in "ACGT"},
                       n_del_skip=sum(1 for pr in col.pileups if pr.is_del or pr.is_refskip))
    return cols


def analyze(bam, label):
    pos0 = POS1 - 1
    win_reads = fetch_reads(bam)
    # restrict to reads covering the site with a real base there
    cov = []
    for r in win_reads:
        q = r["ref2q"].get(pos0)
        r["q_at_site"] = q
        if q is not None and r["seq"] is not None:
            base = r["seq"][q].upper()
            bq = int(r["qual"][q]) if r["qual"] is not None else None
            r["base"] = base
            r["bq"] = bq
            cov.append(r)
    prim = [r for r in cov if not r["dup"] and not r["qcfail"]]
    alt_r = [r for r in prim if r["base"] == "A"]
    ref_r = [r for r in prim if r["base"] == "G"]

    def per_read_mismatch_runs(group):
        """For each read, list reference-positions where its base differs from consensus."""
        cols = refbase_track(bam)
        per = []
        for r in group:
            mm = []
            for rp, q in r["ref2q"].items():
                if abs(rp - pos0) > 20:
                    continue
                b = r["seq"][q].upper()
                c = cols.get(rp, {}).get("cons")
                if c and b != c and b in "ACGT":
                    mm.append(rp)
            per.append(dict(read=r["name"], nm=r["nm"], n_mm_in_20bp=len(mm),
                            mm_pos_rel=[rp - pos0 for rp in mm],
                            has_indel_near=any(op in (1, 2) for op, l in (r["cigartuples"] or []))))
        return per

    def readlen(group):
        return agg([max(r["ref2q"]) - min(r["ref2q"]) + 1 if r["ref2q"] else None for r in group])

    def indel_near(group, bp=25):
        n = 0
        for r in group:
            for op, l in (r["cigartuples"] or []):
                if op in (1, 2):
                    n += 1
                    break
        return n

    feats = dict(label=label, window=FLANK,
                 alt_n=len(alt_r), ref_n=len(ref_r),
                 alt_end_dist=agg([min(r["q_at_site"], (max(r["ref2q"]) - min(r["ref2q"])) - r["q_at_site"]) for r in alt_r]),
                 ref_end_dist=agg([min(r["q_at_site"], (max(r["ref2q"]) - min(r["ref2q"])) - r["q_at_site"]) for r in ref_r]),
                 alt_qpos_frac=agg([r["q_at_site"] / (max(r["ref2q"]) - min(r["ref2q"]) + 1) for r in alt_r]) if alt_r else None,
                 ref_qpos_frac=agg([r["q_at_site"] / (max(r["ref2q"]) - min(r["ref2q"]) + 1) for r in ref_r]) if ref_r else None,
                 alt_readlen_est=agg([(max(r["ref2q"]) - min(r["ref2q"]) + 1) for r in alt_r]) if alt_r else None,
                 ref_readlen_est=agg([(max(r["ref2q"]) - min(r["ref2q"]) + 1) for r in ref_r]) if ref_r else None,
                 alt_nm=agg([r["nm"] for r in alt_r]), ref_nm=agg([r["nm"] for r in ref_r]),
                 alt_softclip=agg([r["softclip"] for r in alt_r]),
                 ref_softclip=agg([r["softclip"] for r in ref_r]),
                 alt_softclipped=sum(1 for r in alt_r if r["softclip"] > 0),
                 ref_softclipped=sum(1 for r in ref_r if r["softclip"] > 0),
                 alt_indel_reads=indel_near(alt_r), ref_indel_reads=indel_near(ref_r),
                 alt_mapq=agg([r["mapq"] for r in alt_r]), ref_mapq=agg([r["mapq"] for r in ref_r]),
                 alt_bq=agg([r["bq"] for r in alt_r]), ref_bq=agg([r["bq"] for r in ref_r]),
                 alt_read1=sum(1 for r in alt_r if r["read1"]), alt_read2=sum(1 for r in alt_r if r["read2"]),
                 ref_read1=sum(1 for r in ref_r if r["read1"]), ref_read2=sum(1 for r in ref_r if r["read2"]),
                 )
    # mismatch profile vs consensus over +/-10bp (recurrent adjacent mismatches would
    # suggest local misalignment rather than a clean SNV)
    cols = refbase_track(bam)
    near = []
    for d in range(-10, 11):
        p0 = pos0 + d
        c = cols.get(p0)
        if not c:
            continue
        noncons = c["tot"] - (c["counts"].get(c["cons"], 0) if c["cons"] else 0)
        near.append(dict(pos=c["pos"], tot=c["tot"], cons=c["cons"], cons_frac=c["cons_frac"],
                         noncons_frac=round(noncons / c["tot"], 3) if c["tot"] else None,
                         del_or_skip=c["n_del_skip"], counts=c["counts"]))
    feats["nearby_columns"] = near
    # per-read mismatch lists (vs consensus) for alt and a sample of ref
    feats["alt_mm_detail"] = per_read_mismatch_runs(alt_r)
    feats["ref_mm_detail_sample"] = per_read_mismatch_runs(ref_r[:40])
    feats["alt_table"] = [dict(name=r["name"], rev=r["is_rev"], mapq=r["mapq"], bq=r["bq"],
                               qpos=r["q_at_site"], readlen=(max(r["ref2q"]) - min(r["ref2q"]) + 1),
                               end_dist=min(r["q_at_site"], (max(r["ref2q"]) - min(r["ref2q"])) - r["q_at_site"]),
                               nm=r["nm"], softclip=r["softclip"], read1=r["read1"],
                               ref_start=r["ref_start"], mate_start=r["mate_start"],
                               dup=r["dup"]) for r in alt_r]
    return feats


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    ap.add_argument("--variant_id", default="VAR0097")
    a = ap.parse_args()
    bt = bam_access.open_tumor()
    bn = bam_access.open_normal()
    rep = dict(variant_id=a.variant_id, locus=f"chr19:{POS1}", ref="G", alt="A",
               tumor=analyze(bt, "tumor"), normal=analyze(bn, "normal"))
    bt.close(); bn.close()
    with open(a.out, "w") as fh:
        json.dump(rep, fh, indent=2)
    for s in ("tumor", "normal"):
        f = rep[s]
        print(f"[{s}] alt_n={f['alt_n']} ref_n={f['ref_n']}")
        print(f"  end_dist alt={f['alt_end_dist']} ref={f['ref_end_dist']}")
        print(f"  qpos_frac alt={f['alt_qpos_frac']} ref={f['ref_qpos_frac']}")
        print(f"  NM alt={f['alt_nm']} ref={f['ref_nm']}")
        print(f"  softclip alt_clipped={f['alt_softclipped']}/{f['alt_n']} ref_clipped={f['ref_softclipped']}/{f['ref_n']}")
        print(f"  indel_reads alt={f['alt_indel_reads']} ref={f['ref_indel_reads']}")
        print(f"  read1/read2 alt={f['alt_read1']}/{f['alt_read2']} ref={f['ref_read1']}/{f['ref_read2']}")
        print("  nearby non-consensus columns:", [(c['pos'], c['noncons_frac'], c['del_or_skip']) for c in f["nearby_columns"] if (c["noncons_frac"] or 0) > 0.03 or c["del_or_skip"]])


if __name__ == "__main__":
    main()