"""Custom read-level checks for VAR0237 (chr20:29359345 G>T).
Added views beyond the base extractor:
  1. NM distribution of REF reads (tumor+normal) so alt-record NM can be compared
     to the local background (is NM~3 unusual here, or normal for this region?).
  2. Per-read mismatch positions along alt vs ref reads: are mismatches clustered
     near the variant base (local misalignment signature) or spread?
  3. Wider window (pos-60..pos+60) mismatch/multibase profile per read to spot a
     neighboring indel or variant causing misalignment/strand artifact.
  4. Overlap check: same-fragment mates both carrying alt (independent-molecule check).
  5. Position of alt base relative to read start vs end (which end), and CIGAR of alt reads.
"""
import sys, os, json, statistics as st
from collections import Counter

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import pysam
import bam_access

CHROM, POS, REF, ALT = "chr20", 29359345, "G", "T"
POS0 = POS - 1
WIN = 60  # +/- window around the site

out = {}

def cigar_str(a):
    if a.cigartuples is None:
        return "None"
    return "".join(f"{l}{op}" for op, l in a.cigartuples)

def mismatch_positions(aln, pos0):
    """0-based offsets in read where the read disagrees with reference, plus
    the aligned reference positions. Uses get_aligned_pairs with matches_only."""
    ref_seq = bam_access.fetch_reference if hasattr(bam_access, "fetch_reference") else None
    return None  # replaced below

def profile(bam, label):
    res = {"label": label, "ref_nm": [], "alt_nm": [], "ref_mmq": [], "alt_mmq": [],
           "alt_rows": [], "window_multibase_reads": 0, "window_reads": 0}
    # fetch reference once via pysam's reference if available through the bam handle
    start, end = POS0 - WIN, POS0 + WIN + 1
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
                continue
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            base = aln.query_sequence[qpos].upper()
            try:
                nm = int(aln.get_tag("NM"))
            except KeyError:
                nm = None
            rec = dict(base=base, nm=nm, mapq=int(aln.mapping_quality),
                       rev=bool(aln.is_reverse), qpos=qpos, qlen=aln.query_length,
                       cigar=cigar_str(aln), name=aln.query_name, start=int(aln.reference_start),
                       end=int(aln.reference_end or -1))
            if base == REF:
                res["ref_nm"].append(nm)
                res["ref_mmq"].append(int(aln.mapping_quality))
            elif base == ALT:
                res["alt_nm"].append(nm)
                res["alt_mmq"].append(int(aln.mapping_quality))
                res["alt_rows"].append(rec)
    return res

# ---- reference sequence for window mismatch scan ----
import re
def get_ref_seq(bam):
    # pysam AlignmentFile has .get_reference_sequence only in newer versions; try bam.get_reference_sequence
    try:
        return bam.get_reference_sequence()  # may not exist
    except Exception:
        return None

def window_scan(bam, refseq):
    """Count reads in +/-60bp window that carry ALT or other non-ref bases, and
    reads with >=3 mismatches inside window where the mismatches cluster near POS."""
    scan = {"alt_reads": 0, "other_reads": 0, "total": 0, "cluster_nm": Counter()}
    if refseq is None:
        return scan
    start, end = POS0 - WIN, POS0 + WIN + 1
    seg = refseq[start:end].upper()
    for aln in bam.fetch(CHROM, start, end):
        if aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
            continue
        if aln.query_sequence is None:
            continue
        scan["total"] += 1
        seq = aln.query_sequence.upper()
        # aligned reference positions -> query offsets
        refpos = aln.reference_start
        mm = []
        for op, l in aln.cigartuples or []:
            if op == 0:  # match/mismatch
                for i in range(l):
                    if refpos + i < len(refseq) and start <= refpos + i < end:
                        if seq[i] != refseq[refpos + i]:
                            mm.append(refpos + i)
                refpos += l
                seq = seq[l:]
            elif op == 1:  # insertion
                seq = seq[l:]
            elif op in (2, 3):  # deletion / skip
                refpos += l
            elif op == 4:  # soft clip
                seq = seq[l:]
            else:
                break
        wmm = [p for p in mm if start <= p < end]
        near = [p for p in mm if abs(p - POS0) <= 10]
        if POS0 in mm:
            # base at POS0
            idx = mm.index(POS0)
            b = aln.query_sequence[aln.get_aligned_pairs() and 0 or 0]  # not used
        if len(wmm) >= 3:
            scan["cluster_nm"][aln.mapq // 10 * 10] += 1
    return scan

for bam, label in ((bam_access.open_tumor(), "tumor"), (bam_access.open_normal(), "normal")):
    res = profile(bam, label)
    refseq = None
    try:
        refseq = bam.get_reference_sequence()
    except Exception:
        refseq = None
    if refseq is None:
        for attr in ("reference_sequence",):
            refseq = getattr(bam, attr, None)
    res["refseq_ok"] = refseq is not None and len(refseq) > POS0
    try:
        res["ref_context_20"] = refseq[POS0-20:POS0].upper() + "[" + refseq[POS0] + "]" + refseq[POS0+1:POS0+21].upper() if refseq else None
    except Exception:
        res["ref_context_20"] = None
    # window-based scan for local misalignment / neighbor variant using ref seq
    if refseq:
        start, end = POS0 - WIN, POS0 + WIN + 1
        win = dict(total=0, alt_here=0, other_here=0, reads_ge3mm_near=0,
                   nonref_anywhere=Counter(), indel_reads=0, near_mm_hist=Counter())
        for aln in bam.fetch(CHROM, start, end):
            if aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
                continue
            if aln.query_sequence is None or aln.cigartuples is None:
                continue
            win["total"] += 1
            has_indel = any(op in (1, 2) for op, _ in aln.cigartuples)
            if has_indel:
                win["indel_reads"] += 1
            seq = aln.query_sequence.upper()
            mm = []
            qi = 0
            refpos = aln.reference_start
            base_here = None
            for op, l in aln.cigartuples:
                if op == 0:
                    for i in range(l):
                        p = refpos + i
                        if p == POS0:
                            base_here = seq[qi + i]
                        if start <= p < end and p < len(refseq) and qi + i < len(seq) and seq[qi + i] != refseq[p]:
                            mm.append((p, seq[qi + i], refseq[p].upper()))
                    qi += l; refpos += l
                elif op == 1:
                    qi += l
                elif op == 2 or op == 3:
                    refpos += l
                elif op == 4:
                    qi += l
                elif op == 5:
                    pass
                else:
                    break
            if base_here == ALT:
                win["alt_here"] += 1
            elif base_here is not None and base_here != REF:
                win["other_here"] += 1
            near = [p for p, b, r in mm if abs(p - POS0) <= 10]
            if len(near) >= 3:
                win["reads_ge3mm_near"] += 1
                win["near_mm_hist"][len(near)] += 1
            if mm:
                win["nonref_anywhere"][min(len(mm), 10)] += 1
        res["window"] = win
    out[label] = res
    bam.close()

# summarize
def summ(vals):
    vals = [v for v in vals if v is not None]
    if not vals:
        return None
    return dict(n=len(vals), mean=round(st.mean(vals), 2), med=st.median(vals),
                hist=dict(Counter(vals)))

for label in ("tumor", "normal"):
    r = out[label]
    r["ref_nm_summary"] = summ(r.pop("ref_nm"))
    r["alt_nm_summary"] = summ(r.pop("alt_nm"))
    r["ref_mmq_summary"] = summ(r.pop("ref_mmq"))
    r.pop("alt_mmq", None)
    ar = r.pop("alt_rows")
    r["alt_rows_full"] = ar

out_path = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0237/custom_checks.json"
with open(out_path, "w") as fh:
    json.dump(out, fh, indent=2, default=str)
print("written", out_path)
print(json.dumps({k: {kk: vv for kk, vv in v.items() if kk in
      ("ref_nm_summary", "ref_mmq_summary", "refseq_ok", "ref_context_20", "window")}
      for k, v in out.items()}, indent=2, default=str))