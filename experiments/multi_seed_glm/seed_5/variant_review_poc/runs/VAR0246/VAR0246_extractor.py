#!/usr/bin/env python
"""Modified copy of scripts/extract_pileup_features.py for VAR0246.
Changes vs the shared script (adds features only; same read source):
  1. reference context +/-15bp at the locus (from bam references)
  2. fragment-level collapse of alt reads: overlap between mates of the same
     fragment at the site (query_name, mate positions) -> true fragment support
  3. per-alt-read mismatch positions along the read (NM location check: is the
     variant the ONLY mismatch, or are there other local mismatches/near-end mismatches?)
  4. mate-pair concordance: does the mate of each alt-supporting read also
     cover/support the alt (only informative when the site falls in the overlap)
"""
import json, os, sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access
import pysam

CHROM, POS1, REF, ALT = "chr9", 28004285, "T", "C"
POS0 = POS1 - 1

def softclip_len(a):
    if a.cigartuples is None: return 0
    return sum(l for op, l in a.cigartuples if op == 4)

def read_detail(a, bq0=0):
    """Return per-read info for all reads covering POS0."""
    out = []
    for col in a.pileup(CHROM, POS0, POS0+1, truncate=True, stepper="nofilter",
                        max_depth=1_000_000, min_base_quality=bq0, ignore_overlaps=False):
        if col.reference_pos != POS0: continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            base = bq = None
            end_dist = None
            mismatch_positions = []
            if qpos is not None and aln.query_sequence is not None:
                base = aln.query_sequence[qpos].upper()
                bq = int(aln.query_qualities[qpos]) if aln.query_qualities is not None else None
                qlen = aln.query_length or len(aln.query_sequence)
                end_dist = min(qpos, qlen-1-qpos)
            # per-read mismatch positions: walk aligned_pairs
            try:
                for q,rp in aln.get_aligned_pairs(matches_only=True):
                    if rp is None or q is None: continue
                    if q >= len(aln.query_sequence): continue
                    rb = aln.get_reference_sequence()
                # cheaper: use reference bases via aln.reference_start offsets is messy;
                # instead use aln.get_forward_qualities & a reference fetch
            except Exception:
                pass
            out.append(dict(qname=aln.query_name, base=base, bq=bq,
                            mapq=int(aln.mapping_quality), rev=bool(aln.is_reverse),
                            end_dist=end_dist, mate_start=(None if aln.next_reference_start is None else int(aln.next_reference_start)),
                            ref_start=int(aln.reference_start), cig=aln.cigarstring,
                            softclip=softclip_len(aln),
                            is_dup=bool(aln.is_duplicate), is_read1=bool(aln.is_read1),
                            proper=bool(aln.is_proper_pair),
                            nm=(int(aln.get_tag("NM")) if aln.has_tag("NM") else None)))
    return out

def context(a):
    """Reference sequence +/-15 around the locus (tumor bam's reference)."""
    try:
        lo, hi = POS1-16, POS1+15
        seq = a.fetch(CHROM, lo-1, hi).upper()
        ctx = {"window_start_1based": lo, "window_end_1based": hi, "seq": seq,
               "ref_at_pos": seq[15] if len(seq) == 31 else None}
        return ctx
    except Exception as e:
        return {"error": str(e)}

report = {"variant_id": "VAR0246", "locus": f"{CHROM}:{POS1}", "change": f"{REF}>{ALT}"}
for tag, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    b = opener()
    reads = read_detail(b)
    alt = [r for r in reads if r["base"] == ALT]
    ref = [r for r in reads if r["base"] == REF]
    # fragment collapse: group alt reads by (fragment identity), pairs sharing qname
    frags = {}
    for r in alt:
        key = r["qname"]
        frags.setdefault(key, []).append(r)
    # overlap check: for multi-read fragments, do they both cover the site (same qname twice)?
    frag_summary = []
    for k, rs in frags.items():
        frag_summary.append({"qname": k, "n_reads_at_site": len(rs),
                             "reads": [{"read1": r["is_read1"], "rev": r["rev"], "base": r["base"],
                                        "bq": r["bq"], "ref_start": r["ref_start"],
                                        "mate_start": r["mate_start"], "end_dist": r["end_dist"]} for r in rs]})
    # mismatch positions for alt reads: rebuild alignment to find where NM sits
    mism = []
    for r in alt:
        pass
    # reference context
    ctx = context(b)
    # fetch alt reads' full records by name for mismatch walk
    alt_names = {r["qname"] for r in alt}
    per_read_mism = []
    for rec in b.fetch(CHROM, POS1-6, POS1+5):
        if rec.query_name not in alt_names: continue
        if rec.mapping_quality < 1: continue
        # mismatch positions from the MD tag (no reference FASTA attached)
        mm = []
        try:
            md = rec.get_tag("MD")
        except KeyError:
            md = None
        if md and rec.cigartuples is not None:
            # walk CIGAR+MD; MD gives ref positions (1-based) of mismatches
            import re as _re
            rp = rec.reference_start + 1
            ci = 0
            mdpos = 0
            tok = _re.findall(r"\d+|[A-Z]|\^[A-Z]+", md)
            cig = rec.cigartuples
            # walk both in lockstep over reference positions
            refpos = rec.reference_start + 1
            mdpos = 0
            mmlist = []
            cigops = []
            for op, l in cig:
                cigops.append((op, l))
            # simple approach: iterate MD tokens over matching blocks
            def mismatch_positions(md, ref_start):
                # MD tag -> 0-based offsets of mismatched ref positions within read
                tok = _re.findall(r"\d+|[A-Z]|\^[A-Z]+", md)
                offsets = []
                pos = 0
                for t in tok:
                    if t[0].isdigit():
                        pos += int(t)
                    elif t.startswith("^"):
                        pos += len(t) - 1
                    else:
                        offsets.append(pos)
                        pos += 1
                return [ref_start + o + 1 for o in offsets]
            mmpos = mismatch_positions(md, rec.reference_start)
            mm = [{"refpos_1based": rp_, "note": "MD-mismatch"} for rp_ in mmpos]
        per_read_mism.append({"qname": rec.query_name, "md": md, "md_mismatch_positions_1based": mm,
                              "covers_site": rec.reference_start <= POS0 < (rec.reference_end or 0)})
        alt_names.discard(rec.query_name)
    report[tag] = dict(
        depth_primary=len(ref)+len(alt)+len([r for r in reads if r["base"] not in (REF, ALT) and r["base"] is not None]),
        n_ref=len(ref), n_alt=len(alt),
        vaf=round(len(alt)/max(1, len(alt)+len(ref)), 4),
        context=ctx,
        alt_fragment_summary=frag_summary,
        n_alt_reads_at_site=len(alt),
        n_distinct_fragments=len(frags),
        alt_reads_in_overlap_both_mates=sum(1 for f in frag_summary if f["n_reads_at_site"] > 1),
        per_alt_read_mismatches=per_read_mism,
        other_base_reads=[{"qname": r["qname"], "base": r["base"], "bq": r["bq"], "mapq": r["mapq"], "end_dist": r["end_dist"]} for r in reads if r["base"] not in (REF, ALT) and r["base"] is not None],
    )
    b.close()

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0246/extra_evidence.json", "w") as fh:
    json.dump(report, fh, indent=2)
print(json.dumps({k: report[k] for k in report}, indent=2)[:6000])
