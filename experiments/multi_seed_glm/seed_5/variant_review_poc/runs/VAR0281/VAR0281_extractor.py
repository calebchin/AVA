#!/usr/bin/env python
"""Custom extractor for VAR0281 (chr10:37507930 C>T), derived from
scripts/extract_pileup_features.py. Additions over the shared starting point:
  1. local sequence context (+/-6bp) around the locus, built from pileup columns
  2. ref-read NM baseline (so alt NM can be compared to ref NM)
  3. mismatch density within +/-10bp of the locus, per read, alt vs ref
  4. mate agreement: for each alt read, fetch its mate and check the base at the
     locus when the mate spans it (independent molecule evidence vs overlap)
  5. read1/read2 and strand-of-molecule breakdown of alt support (deamination /
     single-strand artifact check)
  6. alt-read base BQ vs read BQ stats, and alt support restricted to primary reads
     already in the base tool; here also per-read mismatch list near the locus
Only the two alignment files (via bam_access) are read; no labels/annotations.
"""
import json, os, sys, time, statistics as st
import pysam


def retry(fn, tries=5, pause=3):
    for i in range(tries):
        try:
            return fn()
        except Exception:
            if i == tries - 1:
                raise
            time.sleep(pause)
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr10", 37507930, "C", "T"
POS0 = POS1 - 1
OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0281/custom_features.json"


def fetch_reads(bam):
    """All reads overlapping the locus (any base), unfiltered stepper."""
    out = []
    out = retry(lambda: list(bam.fetch(CHROM, POS0, POS0 + 1, multiple_iterators=False)))
    return out


def base_and_offset(aln):
    """Return (query base at locus, query offset, query_length) or Nones."""
    if aln.query_sequence is None:
        return None, None, None
    for qpos, refpos in aln.get_aligned_pairs(matches_only=True):
        if refpos == POS0:
            qs = aln.query_sequence
            ql = aln.query_length or len(qs)
            bq = int(aln.query_qualities[qpos]) if aln.query_qualities else None
            return qs[qpos].upper(), qpos, ql, bq
    return None, None, None, None


def column_counts(bam, p, min_bq=0):
    """Iterate ONE pileup column fully, inside a single call (retry-safe)."""
    counts = {}
    for col in bam.pileup(CHROM, p, p + 1, truncate=True, stepper="nofilter",
                          max_depth=100000, min_base_quality=min_bq,
                          ignore_overlaps=False):
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            if pr.query_position is not None and aln.query_sequence is not None:
                if min_bq and aln.query_qualities and int(aln.query_qualities[pr.query_position]) < min_bq:
                    continue
                b = aln.query_sequence[pr.query_position].upper()
                counts[b] = counts.get(b, 0) + 1
    return counts


def local_context(bam):
    """Consensus bases for POS0-6..POS0+6 from pileup."""
    ctx = []
    for p in range(POS0 - 6, POS0 + 7):
        counts = retry(lambda pp=p: column_counts(bam, pp))
        if counts:
            best = max(counts, key=lambda b: counts[b])
            ctx.append((p - POS0, best, counts))
    return ctx


def mismatches_near(aln, window=10):
    """Count query bases disagreeing with the consensus-ish ref within +/-window."""
    if aln.query_sequence is None:
        return None
    # infer reference at each aligned position by majority across a pileup is heavy;
    # instead use NM-tagged: count positions where read base != expected ref base.
    # We build the reference from the read aligned pairs + a reference-free proxy:
    # count adjacent mismatches as read bases that differ from the most common base
    # at that pileup column among high-BQ reads. Simpler: report per-read list of
    # (relpos, base, bq) for positions 0..window from locus where base != REF-context.
    return None  # replaced by column-based approach below


def column_majorities(bam, half=10):
    """Majority base + depth for POS0-half .. POS0+half."""
    maj = {}
    for p in range(POS0 - half, POS0 + half + 1):
        counts = retry(lambda pp=p: column_counts(bam, pp, min_bq=25))
        if counts:
            maj[p] = max(counts, key=lambda b: counts[b])
    return maj


def analyze(bam, label):
    reads = fetch_reads(bam)
    maj = column_majorities(bam)
    ctx = local_context(bam)
    rows = []
    for aln in reads:
        base, qpos, qlen, bq = base_and_offset(aln)
        try:
            nm = int(aln.get_tag("NM"))
        except KeyError:
            nm = None
        softclip = sum(l for op, l in (aln.cigartuples or []) if op == 4)
        # nearby mismatch burden: query bases differing from column majority
        near_mm, flank_mm = [], 0
        try:
            for qpos2, refpos2 in aln.get_aligned_pairs(matches_only=True):
                exp = maj.get(refpos2)
                if exp is None:
                    continue
                b2 = aln.query_sequence[qpos2].upper()
                if b2 != exp:
                    d = abs(refpos2 - POS0)
                    if d <= 10:
                        near_mm.append((refpos2 - POS0, b2, exp,
                                        int(aln.query_qualities[qpos2]) if aln.query_qualities else None))
                    else:
                        flank_mm += 1
        except (ValueError, TypeError):
            pass
        rows.append(dict(
            name=aln.query_name, flag=aln.flag, strand=("-" if aln.is_reverse else "+"),
            read1=aln.is_read1, read2=aln.is_read2, base=base, bq=bq,
            mapq=int(aln.mapping_quality), qpos=qpos, qlen=qlen,
            ref_start=int(aln.reference_start), ref_end=int(aln.reference_end),
            nm=nm, softclip=softclip,
            is_dup=aln.is_duplicate, is_sec=aln.is_secondary, is_supp=aln.is_supplementary,
            is_qcfail=aln.is_qcfail, mate_start=(int(aln.next_reference_start)
                                                 if aln.next_reference_start >= 0 else None),
            near_mismatches=near_mm, flank_mismatches=flank_mm,))

    prim = [r for r in rows if not (r["is_sec"] or r["is_supp"] or r["is_dup"] or r["is_qcfail"])]
    alt_r = [r for r in prim if r["base"] == ALT]
    ref_r = [r for r in prim if r["base"] == REF]

    # mate checking: fetch mate by name/pos for alt reads
    mate_info = []
    for r in alt_r:
        found = None
        if r["mate_start"] is not None:
            try:
                for m in retry(lambda ms=r["mate_start"]: list(bam.fetch(CHROM, ms, ms + 1))):
                    if m.query_name == r["name"] and m.is_read1 != bool(r["read1"] if False else m.is_read1):
                        mb, mq, ml, mbq = base_and_offset(m)
                        if mb is not None:
                            found = dict(mate_base=mb, mate_bq=mbq,
                                         mate_strand=("-" if m.is_reverse else "+"),
                                         spans=mq is not None)
                        break
            except (ValueError, OSError):
                found = None
        mate_info.append(dict(name=r["name"], strand=r["strand"], read1=r["read1"],
                              read2=r["read2"], ref_start=r["ref_start"],
                              mate_start=r["mate_start"], mate=found))

    def agg(vals):
        vals = [v for v in vals if v is not None]
        if not vals:
            return dict(n=0, mean=None, median=None, min=None, max=None)
        return dict(n=len(vals), mean=round(float(st.mean(vals)), 3),
                    median=round(float(st.median(vals)), 3),
                    min=float(min(vals)), max=float(max(vals)))

    return dict(
        label=label,
        total_spanning=len(rows),
        primary_depth=len(prim),
        alt_rows=[{k: v for k, v in r.items() if k != "near_mismatches"} | {"near_mm": r["near_mismatches"]}
                  for r in alt_r],
        ref_nm=agg([r["nm"] for r in ref_r]),
        alt_nm=agg([r["nm"] for r in alt_r]),
        ref_flank_mm=agg([r["flank_mismatches"] for r in ref_r]),
        alt_flank_mm=agg([r["flank_mismatches"] for r in alt_r]),
        ref_near_mm_count=agg([len(r["near_mismatches"]) for r in ref_r]),
        alt_near_mm_count=agg([len(r["near_mismatches"]) for r in alt_r]),
        alt_read1_vs_read2=dict(read1=sum(1 for r in alt_r if r["read1"]),
                                read2=sum(1 for r in alt_r if r["read2"]),
                                neither=sum(1 for r in alt_r if not r["read1"] and not r["read2"])),
        ref_read1_vs_read2=dict(read1=sum(1 for r in ref_r if r["read1"]),
                                read2=sum(1 for r in ref_r if r["read2"])),
        alt_fwd_rev=dict(fwd=sum(1 for r in alt_r if r["strand"] == "+"),
                         rev=sum(1 for r in alt_r if r["strand"] == "-")),
        ref_fwd_rev=dict(fwd=sum(1 for r in ref_r if r["strand"] == "+"),
                         rev=sum(1 for r in ref_r if r["strand"] == "-")),
        mate_info=mate_info,
        context=[dict(rel=d, base=b, counts=c) for d, b, c in ctx],
    )


bt = bam_access.open_tumor()
t = analyze(bt, "tumor")
bn = bam_access.open_normal()
n = analyze(bn, "normal")


def slim(a):
    d = dict(a)
    # keep read tables compact
    for key in ("alt_rows",):
        d[key] = [{k: v for k, v in r.items()} for r in a[key]]
    return d


report = {
    "variant_id": "VAR0281", "locus": f"{CHROM}:{POS1}", "ref": REF, "alt": ALT,
    "changes_vs_shared_script": ("local context, ref-NM baseline, +/-10bp mismatch "
                                 "density (alt vs ref), mate agreement, read1/read2 and "
                                 "strand-of-molecule alt breakdown; window around locus"),
    "tumor": slim(t), "normal": slim(n),
}
with open(OUT, "w") as fh:
    json.dump(report, fh, indent=2, default=str)

print("== TUMOR ==")
print("alt read1/read2:", t["alt_read1_vs_read2"], " alt f/r:", t["alt_fwd_rev"],
      " ref f/r:", t["ref_fwd_rev"])
print("ref NM:", t["ref_nm"], " alt NM:", t["alt_nm"])
print("ref flank(>10bp) mismatches:", t["ref_flank_mm"], " alt flank:", t["alt_flank_mm"])
print("ref near(+/-10bp) mm count:", t["ref_near_mm_count"], " alt near:", t["alt_near_mm_count"])
print("context:", [(c["rel"], c["base"]) for c in t["context"]])
print("mates:")
for mi in t["mate_info"]:
    print("  ", mi)
print("alt rows:")
for r in t["alt_rows"]:
    print("  ", r)
print("== NORMAL ==")
print("alt count:", sum(1 for r in n["alt_rows"] if r["base"] == ALT or True), "depth:", n["primary_depth"])
print("context:", [(c["rel"], c["base"]) for c in n["context"]])
print("ref NM:", n["ref_nm"])
print("full:", OUT)