"""Custom probe for VAR0284 chr2:42934941 C>A (my copy; shared script unmodified).

Added views I judged relevant:
  - per-alt-read detailed geometry: aligned length, base index at locus,
    distance to each read end, read1/read2 flag (first-cycle context)
  - mate-corroboration: fetch each alt fragment's mate and, if it overlaps
    the locus, report the mate's base there
  - local sequence context: per-base consensus in a +/-6bp window from the
    REF reads (detects neighboring-mismatch / low-complexity context)
  - non-alt "other" base reads in normal (what is it, BQ/MQ)
"""
import sys, os, json, collections
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr2", 42934941, "C", "A"
P0 = POS - 1  # 0-based
WIN = 6


def base_at(read, p0):
    """Return (base, bq) that `read` carries at 0-based ref position p0, else None."""
    if not (read.reference_start <= p0 < read.reference_end):
        return None
    off = p0 - read.reference_start
    if read.query_sequence is None:
        return None
    ref_off = read.reference_start
    qpos = 0
    for op, ln in read.cigartuples or []:
        if op == 0:  # M
            if ref_off <= p0 < ref_off + ln:
                qidx = qpos + (p0 - ref_off)
                q = read.query_sequence[qidx]
                b = read.query_qualities[qidx] if read.query_qualities else None
                return (q, b)
            ref_off += ln
            qpos += ln
        elif op in (2, 3):  # D, N
            ref_off += ln
        elif op == 1:  # I
            qpos += ln
        elif op == 4:  # S
            qpos += ln
    return None


def window_context(reads, p0):
    """Per-position base counts (reference orientation) from the given reads."""
    ctx = {}
    for p in range(p0 - WIN, p0 + WIN + 1):
        cnt = collections.Counter()
        for r in reads:
            if r.reference_start <= p < r.reference_end and not r.is_unmapped:
                b = base_at(r, p)
                if b:
                    cnt[b[0]] += 1
        ctx[p + 1] = dict(cnt)
    return ctx


def mate_support(bf, read, p0):
    """Fetch the mate of `read`; if it spans p0, return its base there."""
    try:
        m = bf.mate(read)
    except Exception as e:
        return ("mate_fetch_failed", str(e)[:40])
    if m is None or m.is_unmapped:
        return ("mate_unmapped", None)
    b = base_at(m, p0)
    return ("overlap" if b else "no_overlap",
            {"base": b[0] if b else None, "bq": b[1] if b else None,
             "is_reverse": m.is_reverse, "start": m.reference_start + 1,
             "mapq": m.mapping_quality, "nm": m.get_tag("NM") if m.has_tag("NM") else None})


out = {"variant": f"{CHROM}:{POS} {REF}>{ALT}"}

# ---------- TUMOR ----------
tb = open_tumor()
treads = [r for r in tb.fetch(CHROM, P0 - 1, P0 + 1) if not r.is_unmapped and not r.is_secondary and not r.is_supplementary]
alt, ref, other = [], [], []
for r in treads:
    b = base_at(r, P0)
    if not b:
        continue
    if b[0] == ALT:
        alt.append(r)
    elif b[0] == REF:
        ref.append(r)
    else:
        other.append(r)

out["tumor_counts"] = {"alt": len(alt), "ref": len(ref), "other": len(other), "total_spanning": len(treads)}

# alt read geometry
alt_detail = []
for r in alt:
    b = base_at(r, P0)
    left = P0 - r.reference_start                 # bases from aligned left end
    right = r.reference_end - 1 - P0              # bases to aligned right end
    cig_left = left + (r.query_alignment_start if r.cigartuples else 0)  # approx in-read offset
    is_last_aligned_base = (right == 0)
    d = mate_support(tb, r, P0)
    alt_detail.append({
        "qname": r.query_name,
        "strand": "-" if r.is_reverse else "+",
        "read1" if r.is_read1 else "read2": True,
        "ref_start_1based": r.reference_start + 1,
        "ref_end_1based": r.reference_end,
        "aligned_len": r.reference_end - r.reference_start,
        "query_len": r.query_alignment_length,
        "left_dist": left, "right_dist": right,
        "min_end_dist": min(left, right),
        "is_last_aligned_base": is_last_aligned_base,
        "baseq_at_locus": b[1],
        "mapq": r.mapping_quality,
        "nm": r.get_tag("NM") if r.has_tag("NM") else None,
        "mate": d,
    })
out["alt_read_detail"] = alt_detail

# ref reads: any ref read near-end mismatch pattern? and non-locus mismatch burden context
out["ref_read_strand_counts"] = {
    "fwd": sum(1 for r in ref if not r.is_reverse),
    "rev": sum(1 for r in ref if r.is_reverse),
}
out["read1_read2_of_alt"] = {
    "alt_read1": sum(1 for r in alt if r.is_read1),
    "alt_read2": sum(1 for r in alt if r.is_read2),
}

# local sequence context from REF reads (base counts per position)
out["context_from_ref_reads"] = window_context(ref, P0)

# "other" reads detail
out["other_reads"] = [
    {"qname": r.query_name, "base": base_at(r, P0), "strand": "-" if r.is_reverse else "+",
     "mapq": r.mapping_quality, "start": r.reference_start + 1}
    for r in other
][:5]

# duplicate-level: query names / starts of alt fragments
out["alt_fragment_starts_1based"] = sorted(set(r.reference_start + 1 for r in alt))

tb.close()

# ---------- NORMAL ----------
nb = open_normal()
nreads = [r for r in nb.fetch(CHROM, P0 - 1, P0 + 1) if not r.is_unmapped and not r.is_secondary and not r.is_supplementary]
ncnt = collections.Counter()
noth, nalt = [], []
for r in nreads:
    b = base_at(r, P0)
    if not b:
        continue
    ncnt[b[0]] += 1
    if b[0] == ALT:
        nalt.append(r)
    elif b[0] != REF:
        noth.append(r)
out["normal_base_counts"] = dict(ncnt)
out["normal_alt_reads"] = len(nalt)
out["normal_other_detail"] = [
    {"qname": r.query_name, "base": base_at(r, P0), "strand": "-" if r.is_reverse else "+",
     "mapq": r.mapping_quality} for r in noth
][:5]
nb.close()

with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "custom_probe.json"), "w") as f:
    json.dump(out, f, indent=2, default=str)
print(json.dumps({k: out[k] for k in ["tumor_counts", "normal_base_counts", "normal_alt_reads",
                                      "read1_read2_of_alt", "ref_read_strand_counts",
                                      "alt_fragment_starts_1based"]}, indent=2))
print("alt geometry:")
for d in alt_detail:
    print("  ", json.dumps(d))
print("context around locus (1-based, from REF reads):")
for p in sorted(out["context_from_ref_reads"]):
    tag = " <-- LOCUS" if p == POS else ""
    print(f"   {p}: {out['context_from_ref_reads'][p]}{tag}")