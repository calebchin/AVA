#!/usr/bin/env python
"""Custom read-level probe for VAR0115 chr19:55767455 T>A.

Copied conceptually from the shared extract_pileup_features.py (unchanged shared
script untouched); this copy ADDS:
  - MQ histogram of ALL reads at the locus (is low-MQ a regional or alt-specific trait?)
  - per-read mismatch detail (MD tag) for alt reads: where are extra mismatches?
  - neighbor-window alt counts +/-15 bp (nearby variant / error cluster)
  - mate info + overlapping-pair concordance for alt reads
  - local sequence context around the alt base (homopolymer check)
Writes only to this directory.
"""
import json, os, sys, collections, statistics as st
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr19", 55767455, "T", "A"
POS0 = POS1 - 1
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "extra_features.json")

def mismatch_detail(aln, pos0):
    """List mismatches for this alignment around the locus using MD tag."""
    try:
        md = aln.get_forward_sequence and aln.get_tag("MD")
    except KeyError:
        md = None
    hits = []
    seq = aln.query_sequence
    qual = aln.query_qualities
    for ap in aln.get_aligned_pairs(matches_only=False):
        qpos, rpos = ap[0], ap[1]
        if rpos is None or qpos is None:
            continue
        if abs(rpos - pos0) > 40:
            continue
        qbase = seq[qpos].upper() if seq else None
        if qbase in ("a", "c", "g", "t"):
            # MD tag is cleaner; but aligned_pairs doesn't tell ref base. Build via MD:
            pass
    return md

def md_mismatches(aln):
    """Parse MD tag -> [(refpos0, ref_base, query_base, qual)] relative to reference."""
    try:
        md = aln.get_tag("MD")
    except KeyError:
        return None, None
    cig = aln.cigartuples
    seq = aln.query_sequence
    qual = aln.query_qualities
    # walk reference/query using full cigar + md in parallel (simple approach:
    # use get_aligned_pairs to get query<->ref map, then MD for the ref bases)
    rmap = {}
    for qpos, rpos in aln.get_aligned_pairs(matches_only=True):
        if rpos is None or qpos is None:
            continue
        rmap[rpos] = qpos
    out = []
    # parse MD: numbers = match runs, letters = mismatch, ^N = deletion
    num, refpos, i = 0, aln.reference_start, 0
    md = md.lstrip("^").replace("^", "")
    while i < len(md):
        c = md[i]
        if c.isdigit():
            num = num * 10 + int(c); i += 1; continue
        if c in "ACGTN":
            if num:
                refpos += num; num = 0
            qpos = rmap.get(refpos)
            qb = seq[qpos].upper() if qpos is not None and seq else "?"
            q_ = int(qual[qpos]) if qpos is not None and qual is not None else None
            out.append(dict(refpos=refpos + 1, ref=c, query=qb, qual=q_))
            refpos += 1
        else:  # deletion: MD like "^AC"
            pass  # simplified: treat next run of letters as deletion -- handled below
        i += 1
        num = 0 if not c.isdigit() else num
    # deletions from MD appear as ^...; above stripped crudely. Re-do properly:
    return out, md

def md_parse_proper(aln):
    """Robust MD parse including deletions (just count chars; deletion letters skipped in mapping anyway)."""
    try:
        md = aln.get_tag("MD")
    except KeyError:
        return None
    return md

def profile(bam, name):
    res = {"name": name}
    reads = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        reads = [pr.alignment for pr in col.pileups]
    mq_hist = collections.Counter(int(r.mapping_quality) for r in reads
                                  if not (r.is_secondary or r.is_supplementary or r.is_duplicate))
    res["mq_hist_all_primary"] = dict(sorted(mq_hist.items()))
    # local sequence context from any read covering wider
    ctx = None
    for r in reads:
        if r.reference_start <= POS0 - 10 and (r.reference_end or 0) >= POS0 + 11 and not r.is_reverse:
            qpos = POS0 - r.reference_start
            if r.cigartuples and all(op == 0 for op, l in r.cigartuples):
                seq = r.query_sequence
                ctx = seq[max(0, qpos - 15):qpos] + "[" + seq[qpos] + "]" + seq[qpos + 1:qpos + 15]
                break
    res["local_context"] = ctx
    # neighbor window counts for alt base in ±15bp
    win = {}
    for p in range(POS0 - 15, POS0 + 16):
        cnt = 0; tot = 0
        for col in bam.pileup(CHROM, p, p + 1, truncate=True, stepper="nofilter",
                              max_depth=1_000_000, min_base_quality=0):
            if col.reference_pos != p:
                continue
            for pr in col.pileups:
                a = pr.alignment
                if a.is_secondary or a.is_supplementary or a.is_duplicate or pr.query_position is None:
                    continue
                tot += 1
                if a.query_sequence[pr.query_position].upper() == ALT:
                    cnt += 1
        if p != POS0:
            win[p + 1] = dict(alt=cnt, tot=tot)
    res["window_alt_counts_nearby"] = win
    # alt reads detail
    detail = []
    for a in reads:
        if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
            continue
        # find qpos at POS0
        qpos = None
        for qp, rp in a.get_aligned_pairs(matches_only=True):
            if rp == POS0:
                qpos = qp; break
        if qpos is None or a.query_sequence is None:
            continue
        if a.query_sequence[qpos].upper() != ALT:
            continue
        qlen = a.query_length or len(a.query_sequence)
        mdstr = md_parse_proper(a)
        extra_mm = []
        if mdstr:
            # walk MD alongside aligned pairs
            rmap = {rp: qp for qp, rp in a.get_aligned_pairs(matches_only=True)}
            i2, refpos, run = 0, a.reference_start, 0
            while i2 < len(mdstr):
                c = mdstr[i2]
                if c.isdigit():
                    run = run * 10 + int(c); i2 += 1; continue
                if c == "^":
                    i2 += 1
                    while i2 < len(mdstr) and mdstr[i2] in "ACGTN":
                        refpos += 1; i2 += 1
                    continue
                if c in "ACGTN":
                    if run:
                        refpos += run; run = 0
                    qp = rmap.get(refpos)
                    qb = a.query_sequence[qp].upper() if qp is not None and a.query_sequence else "?"
                    q_ = int(a.query_qualities[qp]) if qp is not None and a.query_qualities is not None else None
                    extra_mm.append(dict(refpos=refpos + 1, ref=c, query=qb, qual=q_))
                    refpos += 1
                i2 += 1
        mate = None
        try:
            mate = a.get_tag("MC")
        except KeyError:
            pass
        detail.append(dict(
            strand=("-" if a.is_reverse else "+"), mapq=int(a.mapping_quality),
            bq=int(a.query_qualities[qpos]) if a.query_qualities is not None else None,
            end_dist=min(qpos, qlen - 1 - qpos), start=int(a.reference_start),
            read_len=qlen, cigar=a.cigarstring, nm=int(a.get_tag("NM")) if a.has_tag("NM") else None,
            md=mdstr,
            extra_mismatches=extra_mm,
            mate_chrom=("=" if a.mate_is_unmapped is False else None) if not a.is_unmapped else None,
            mate_refname=a.next_reference_name if not a.is_unmapped else None,
            mate_start=int(a.next_reference_start) if a.next_reference_start >= 0 else None,
            mate_cigar=mate, insert_size=int(a.template_length), prog_pair=bool(a.is_proper_pair),
            # does the read cover the locus comfortably (>=10bp each side)?
            covers_left=(qpos >= 10), covers_right=((qlen - 1 - qpos) >= 10),
        ))
    res["alt_read_detail_" + name] = detail
    # ref reads NM + end_dist baseline (sample of 30)
    refdet = []
    for a in reads:
        if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
            continue
        qpos = None
        for qp, rp in a.get_aligned_pairs(matches_only=True):
            if rp == POS0:
                qpos = qp; break
        if qpos is None or a.query_sequence is None:
            continue
        if a.query_sequence[qpos].upper() != REF:
            continue
        refdet.append(dict(mapq=int(a.mapping_quality),
                           nm=int(a.get_tag("NM")) if a.has_tag("NM") else None,
                           bq=int(a.query_qualities[qpos]) if a.query_qualities is not None else None,
                           start=int(a.reference_start), strand=("-" if a.is_reverse else "+")))
    res["ref_read_detail_" + name] = refdet
    # overlapping pairs: do both mates of a fragment support alt?
    frags = collections.defaultdict(list)
    for a in reads:
        if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
            continue
        qp = None
        for q_, rp in a.get_aligned_pairs(matches_only=True):
            if rp == POS0:
                qp = q_; break
        if qp is None or a.query_sequence is None:
            continue
        frags[a.query_name].append(a.query_sequence[qp].upper())
    res["fragment_support_" + name] = {
        n: sum(1 for v in frags.values() if len(v) == 2 and v.count(ALT) == n and REF not in v) + n_alt if False else None
        for n in ()}
    both_alt = sum(1 for v in frags.values() if len(v) == 2 and v == [ALT, ALT])
    mixed = sum(1 for v in frags.values() if len(v) == 2 and ALT in v and REF in v)
    res.setdefault("fragment_summary_" + name, {})
    res["fragment_summary_" + name] = dict(
        fragments=len(frags),
        both_mates_alt=both_alt, one_alt_one_ref=mixed,
        both_alt_details=[k for k, v in frags.items() if len(v) == 2 and v == [ALT, ALT]][:10],
        mixed_details=[(k, v) for k, v in frags.items() if len(v) == 2 and ALT in v and REF in v][:10],
    )
    return res

def main():
    out = {}
    for name, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
        bam = opener()
        out[name] = profile(bam, name)
        bam.close()
    with open(OUT, "w") as f:
        json.dump(out, f, indent=1)
    # console summary
    for name in out:
        o = out[name]
        print("===", name.upper(), "===")
        print("MQ hist (all primary):", o["mq_hist_all_primary"])
        print("local ctx:", o["local_context"])
        print("fragments:", o["fragment_summary_" + name])
        for d in o["alt_read_detail_" + name]:
            extra = d["extra_mismatches"]
            others = [f"{e['refpos']}{e['ref']}>{e['query']}({e['qual']})" for e in extra
                      if not (e["refpos"] == POS1 and e["query"] == ALT.upper())]
            print(f"  {name}: mq={d['mapq']} bq={d['bq']} end={d['end_dist']} len={d['read_len']} nm={d['nm']} cigar={d['cigar']} start={d['start']} strand={d['strand']} matestart={d['mate_start']} proper={d['prog_pair']} extraMM={others} covL/R={d['covers_left']}/{d['covers_right']}")
        nms = [r["nm"] for r in o["ref_read_detail_" + name]]
        mqs = [r["mapq"] for r in o["ref_read_detail_" + name]]
        print(f"  ref baseline: NM mean={st.mean(nms) if nms else None} dist={collections.Counter(nms)} ; MQ<30 fraction={sum(1 for m in mqs if m<30)}/{len(mqs)}")
    print("window nonzero alt nearby:", {k: v for k, v in out["tumor"]["window_alt_counts_nearby"].items() if v["alt"] > 0})
    print("saved", OUT)

if __name__ == "__main__":
    main()