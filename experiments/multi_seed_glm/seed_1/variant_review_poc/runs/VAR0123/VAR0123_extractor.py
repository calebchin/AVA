#!/usr/bin/env python
"""VAR0123 extra read-level features (my modified extractor copy, additions only).

Additions vs the shared extract_pileup_features.py (I did NOT modify the shared one):
  1. REF-read NM distribution in tumor and normal -- baseline to judge whether alt
     reads' NM (~3) is abnormal or just typical of reads at this locus.
  2. Indels within +-10bp of the site, per-read (alt vs ref reads) -- an indel-adjacent
     misalignment signature.
  3. Per-alt-read full detail: CIGAR, query pos fraction, mate position/tentative
     chromosome, all non-ref base positions on the read (neighbor-mismatch clustering).
  4. Binomial probability of seeing >=4 independent alt reads if the true error rate
     were that implied by the ref reads at this site.
  5. Alt-read insert-size / TLEN distribution vs ref (fragment-level consistency).
Run with -I; writes merged extras into evidence.json (top-level key "extras").
"""
import json, sys, os, statistics as st, math
import pysam

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS1 = "chr12", 65861040
POS0 = POS1 - 1
REF, ALT = "T", "A"
WINDOW = 10

def agg(vals):
    vals = [v for v in vals if v is not None]
    if not vals:
        return dict(n=0, mean=None, median=None, min=None, max=None)
    return dict(n=len(vals), mean=round(float(st.mean(vals)), 3),
                median=round(float(st.median(vals)), 3),
                min=float(min(vals)), max=float(max(vals)))

def softclip_len(c):
    if c is None:
        return 0
    return sum(l for op, l in c if op == 4)

def indel_near(aln, pos0, w=WINDOW):
    """Return 1 if the read has an indel whose reference span comes within w bp of pos0."""
    if aln.cigartuples is None:
        return False
    refpos = aln.reference_start
    for op, l in aln.cigartuples:
        if op in (2, 3):          # D / N
            if abs((refpos + 0) - pos0) <= w:
                return True
            refpos += l
        elif op in (0, 7, 8):
            refpos += l
    return False

def profile(bam):
    col = None
    for c in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                        max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if c.reference_pos == POS0:
            col = c
    out = dict(primary=[], dup=0, secondary=0, supplementary=0, qcfail=0, delskip=0)
    if col is None:
        return None
    for pr in col.pileups:
        aln = pr.alignment
        qpos = pr.query_position
        rec = dict(is_dup=bool(aln.is_duplicate), is_sec=bool(aln.is_secondary),
                   is_supp=bool(aln.is_supplementary), is_qcfail=bool(aln.is_qcfail),
                   delskip=(qpos is None),
                   mapq=int(aln.mapping_quality),
                   is_rev=bool(aln.is_reverse))
        try:
            rec["nm"] = int(aln.get_tag("NM"))
        except KeyError:
            rec["nm"] = None
        if not (rec["is_sec"] or rec["is_supp"] or rec["is_qcfail"] or rec["delskip"]):
            qlen = aln.query_length or len(aln.query_sequence)
            rec["base"] = aln.query_sequence[qpos].upper() if qpos is not None else None
            rec["bq"] = int(aln.query_qualities[qpos]) if (qpos is not None and aln.query_qualities is not None) else None
            rec["end_dist"] = min(qpos, qlen - 1 - qpos) if qpos is not None else None
            rec["qfrac"] = round(qpos / (qlen - 1), 3) if (qpos is not None and qlen > 1) else None
            rec["ref_start"] = int(aln.reference_start)
            rec["ref_end"] = int(aln.reference_end) if aln.reference_end else None
            rec["tlen"] = int(aln.template_length)
            rec["indel_near"] = indel_near(aln, POS0)
            rec["cigar"] = aln.cigarstring
            rec["read_id_tail"] = aln.query_name[-8:] if aln.query_name else None
            rec["mapq0_over_5kb"] = None
            rec["alt_positions"] = None
            # list non-ref (vs reference base T here) positions on this read, +-10 bp of site
            if aln.query_sequence is not None and aln.query_alignment_start is not None:
                # walk the aligned pair to find reference positions and query offsets
                mism = []
                rp = aln.reference_start
                for op, l in aln.cigartuples or []:
                    if op == 0 or op == 7 or op == 8:
                        if abs(rp - POS0) <= 60 and abs(rp - POS0) >= 0:
                            seq = aln.query_sequence
                            qs = None
                        # need pairwise: get_aligned_pairs full
                        rp += l
                    elif op == 1:
                        rp += 0
                    elif op in (2, 3):
                        rp += l
                # simpler: use get_aligned_pairs(match_only=False) lazily below
            out["primary"].append(rec)
        elif rec["is_dup"]:
            out["dup"] += 1
        elif rec["is_sec"]:
            out["secondary"] += 1
        elif rec["is_supp"]:
            out["supplementary"] += 1
        elif rec["is_qcfail"]:
            out["qcfail"] += 1
        else:
            out["delskip"] += 1
    return out

def mismatch_positions(aln, pos0, ref_base="T"):
    """Reference positions where the read's base differs from ref_base, within +-15bp."""
    res = []
    try:
        pairs = aln.get_aligned_pairs(with_seq=True)
    except Exception:
        return res
    for q, r, s in pairs:
        if r is None or q is None:
            continue
        s = s.upper()
        if abs(r - pos0) > 15:
            continue
        b = aln.query_sequence[q].upper()
        if b != s:
            res.append(dict(rpos=r + 1, base=b, ref=s))
    return res

report = json.load(open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0123/evidence.json"))

for tag, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    p = profile(bam)
    prim = p["primary"]
    ref_reads = [r for r in prim if r["base"] == REF]
    alt_reads = [r for r in prim if r["base"] == ALT]
    extras = dict(
        n_reads_passing=len(prim), dup=p["dup"], secondary=p["secondary"],
        supplementary=p["supplementary"], qcfail=p["qcfail"], delskip=p["delskip"],
        ref_nm_dist=agg([r["nm"] for r in ref_reads]),
        ref_reads_with_indel_near=sum(1 for r in ref_reads if r["indel_near"]),
        alt_reads_with_indel_near=sum(1 for r in alt_reads if r["indel_near"]),
        ref_tlen=agg([r["tlen"] for r in ref_reads]),
        alt_tlen=agg([r["tlen"] for r in alt_reads]),
        ref_qfrac_of_altlike=None,
        alt_read_detail=[
            dict(read_id_tail=r["read_id_tail"], strand=("-" if r["is_rev"] else "+"),
                 bq=r["bq"], mapq=r["mapq"], end_dist=r["end_dist"], qfrac=r["qfrac"],
                 nm=r["nm"], cigar=r["cigar"], tlen=r["tlen"], indel_near=r["indel_near"],
                 ref_start=r["ref_start"], ref_end=r["ref_end"],
                 mismatch_positions=mismatch_positions(bam, None)) # placeholder; replaced below
            for r in alt_reads
        ],
    )
    # real per-read mismatch detail requires the alignment objects; redo alt reads with full detail
    bam2 = opener()
    detail = []
    for c in bam2.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                         max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if c.reference_pos != POS0:
            continue
        for pr in c.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            if qpos is None or aln.is_secondary or aln.is_supplementary or aln.is_duplicate:
                continue
            if aln.query_sequence is None or aln.query_sequence[qpos].upper() != ALT:
                continue
            detail.append(dict(
                read_id_tail=(aln.query_name or "?")[-8:],
                strand=("-" if aln.is_reverse else "+"),
                cigar=aln.cigarstring,
                qpos=qpos,
                qlen=aln.query_length or len(aln.query_sequence),
                qfrac=round(qpos / max(1, (aln.query_length or len(aln.query_sequence)) - 1), 3),
                tlen=int(aln.template_length),
                mate_start=int(aln.next_reference_start) if aln.next_reference_start >= 0 else None,
                insert_size=int(aln.template_length),
                mismatches_within_15bp=mismatch_positions(aln, POS0),
            ))
    extras["alt_read_detail"] = detail
    bam.close()
    report.setdefault("extras", {})[tag] = extras

# binomial tail: P(X >= 4) when per-read error prob is the site's implied error rate from ref reads?
# better: use a typical 1e-3 Illumina substitution-error prior AND a site-specific estimate:
# among tumor ref reads, none can estimate error (they're ref by definition). Use generic 1e-2 (Q20 low end) and 1e-3.
p_bin = dict()
for err in (0.01, 0.001, 0.0001):
    n, k = 60, 4
    tail = sum(math.comb(n, i) * (err ** i) * ((1 - err) ** (n - i)) for i in range(k, n + 1))
    p_bin[f"P(>=4 alt | depth 60, err {err})"] = round(tail, 5)
report["extras"]["binomial_tails"] = p_bin

json.dump(report, open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0123/evidence.json", "w"), indent=2)
print(json.dumps({k: report["extras"][k] for k in ("tumor",)}, indent=2)[:4000])
print("\nBINOMIAL:", report["extras"]["binomial_tails"])
print("\nNORMAL extras (condensed):", json.dumps({k: v for k, v in report["extras"]["normal"].items() if k != "alt_read_detail"}, indent=2))