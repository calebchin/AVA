#!/usr/bin/env python
"""Custom addendum evidence for VAR0035 chr9:88422638 C>A (my own copy-local script).
Adds: per-alt-read cigar/MD mismatch detail, indel proximity, read-sequence context
(as base-called), mate overlap / fragment info, and a +/-30bp window scan of C>A
counts by strand to look for context-dependent artifact clustering.
"""
import sys, json, os
import pysam

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS = "chr9", 88422638   # 1-based
POS0 = POS - 1
REF, ALT = "C", "A"

def cigar_str(a):
    return "".join(f"{l}{op}" for op, l in (a.cigartuples or []))

def md_tag(a):
    try:
        return a.get_tag("MD")
    except KeyError:
        return None

def query_context(a, qpos, flank=8):
    seq = a.query_sequence
    if seq is None or qpos is None:
        return None, None, None
    lo, hi = max(0, qpos - flank), min(len(seq), qpos + flank + 1)
    return seq[lo:hi], qpos - lo, len(seq) - 1 - hi  # context, offset of var base in ctx, trailing len

def collect2(bam):
    """Robust: use get_aligned_pairs to map POS to query index."""
    out = []
    for a in bam.fetch(CHROM, POS0, POS0 + 1):
        if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
            continue
        qpos = None
        for qp, rp in a.get_aligned_pairs(matches_only=False):
            if rp == POS0:
                qpos = qp
                break
        out.append(dict(align=a, qpos=qpos))
    return out

def describe_read(rec, want_base):
    a, qpos = rec["align"], rec["qpos"]
    d = dict(name=a.query_name, strand=("-" if a.is_reverse else "+"),
             start=a.reference_start + 1, cigar=cigar_str(a), mapq=a.mapping_quality,
             qstart=None, qend=None, dist_to_qstart=None, dist_to_qend=None,
             nm=int(a.get_tag("NM")) if a.has_tag("NM") else None, md=md_tag(a),
             indels=a.get_aligned_pairs(matches_only=False, with_seq=False) and None)
    if qpos is not None:
        qlen = len(a.query_sequence)
        d["qstart"] = qpos
        d["dist_to_qstart"] = qpos
        d["dist_to_qend"] = qlen - 1 - qpos
        d["base"] = a.query_sequence[qpos].upper()
        d["bq"] = int(a.query_qualities[qpos])
        ctx, off, trail = query_context(a, qpos)
        d["ctx"] = ctx
        d["var_in_ctx_off"] = off
    else:
        d["base"] = None
        d["bq"] = None
        d["note"] = "deletion or spanning-with-no-base"
    # indel proximity: any I/D within the read, with query distance to variant base if known
    idists = []
    qacc = 0
    if qpos is not None:
        for op, l in (a.cigartuples or []):
            if op in (1, 2):
                # approximate query distance from variant base for insertions
                idists.append((op, l, abs(qacc - qpos) if op == 1 else None))
            qacc += l if op in (0, 1, 4, 7, 8) else 0
    d["indels_near"] = idists[:6]
    # mate info
    d["mate_pos"] = a.next_reference_start + 1 if a.next_reference_start >= 0 else None
    d["tlen"] = a.template_length
    d["first_in_pair"] = bool(a.is_read1)
    return d

def window_scan(bam, width=30):
    """Count A-supporting reads at each C-reference position within +/- width bp,
    split by read strand, to detect context clusters of C>A mismatches."""
    from collections import Counter
    res = {}
    for p in range(POS - width, POS + width + 1):
        p0 = p - 1
        cnt = Counter()
        for a in bam.fetch(CHROM, p0, p0 + 1):
            if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
                continue
            if a.query_sequence is None:
                continue
            qpos = None
            for qp, rp in a.get_aligned_pairs(matches_only=False):
                if rp == p0:
                    qpos = qp
                    break
            if qpos is None:
                cnt["del"] += 1
                continue
            b = a.query_sequence[qpos].upper()
            key = ("fwd" if not a.is_reverse else "rev") + ":" + b
            cnt[key] += 1
        res[p] = dict(cnt)
    return res

def main():
    report = {}
    for tag, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
        bam = opener()
        recs = collect2(bam)
        alts, refs = [], []
        for rec in recs:
            a, qpos = rec["align"], rec["qpos"]
            if qpos is None:
                continue
            b = a.query_sequence[qpos].upper()
            if b == ALT:
                rec["read_qpos_abs"] = qpos
                alts.append(describe_read(rec, ALT))
            elif b == REF:
                refs.append(rec)
        report[tag] = dict(alt_reads=alts, n_ref=len(refs),
                           ref_reads_sample=[describe_read(r, REF) for r in refs[:5]],
                           window_scan=window_scan(bam))
        bam.close()
    outp = os.path.join(os.path.dirname(os.path.abspath(__file__)), "VAR0035_addon_evidence.json")
    with open(outp, "w") as fh:
        json.dump(report, fh, indent=2, default=str)
    # console summary: alt reads + window C>A counts
    for tag in report:
        print(f"== {tag} alt reads ==")
        for d in report[tag]["alt_reads"]:
            print(json.dumps(d, default=str))
        ws = report[tag]["window_scan"]
        cas = []
        for p in sorted(ws, key=int):
            c = ws[p]
            fa = c.get("fwd:A", 0); ra = c.get("rev:A", 0)
            fc = c.get("fwd:C", 0) + c.get("fwd:c", 0)
            rc = c.get("rev:C", 0) + c.get("rev:c", 0)
            if fa + ra > 0:
                tot = sum(v for k, v in c.items() if ":" in k)
                cas.append((p, fa, ra, tot))
        print(f"== {tag} positions with 'A' in +/-30bp (pos, fwdA, revA, tot) ==")
        print(cas)

if __name__ == "__main__":
    main()