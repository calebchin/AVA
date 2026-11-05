#!/usr/bin/env python
"""VAR0241 custom extractor -- my modified copy of the shared script.
Added features over the stock extractor:
  * +/-10bp tumor window: per-position minor (non-ref) mismatch counts
    (recurrent same-position minor alleles => local misalignment signature)
  * per-alt-read: query offset, distance from read START and from aligned END,
    CIGAR string, strand, neighbor base qualities, template/mate info
  * fragment-level grouping: alt reads grouped by fragment (query name) and by
    first-in-pair, so mates of the same fragment spanning the locus are visible
  * consensus reference context (homopolymer / context check) from high-BQ reads
  * same window profile computed in the NORMAL for comparison
No verdict logic here.
"""
import argparse, json, sys
from collections import Counter
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

W = 10


def is_primary(a):
    return not (a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail)


def qoffset_of(a, pos0):
    rp = a.reference_start
    qp = 0
    for op, l in (a.cigartuples or []):
        if op == 0:
            if rp <= pos0 < rp + l:
                return qp + (pos0 - rp)
            rp += l; qp += l
        elif op == 1:
            qp += l
        elif op in (2, 3):
            rp += l
        elif op == 4:
            qp += l
    return None


def profile(bam, chrom, pos1, ref, alt):
    pos0 = pos1 - 1
    lo, hi = pos0 - W, pos0 + W + 1

    # reads covering the locus
    loc = []
    for col in bam.pileup(chrom, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos == pos0:
            loc = [pr.alignment for pr in col.pileups]

    # window mismatch profile: per position, count bases with BQ>=20 relative to
    # that position's own high-BQ consensus; report non-consensus minor alleles
    win_counts = {}
    for col in bam.pileup(chrom, lo, hi, truncate=False, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        p = col.reference_pos
        for pr in col.pileups:
            a = pr.alignment
            if not is_primary(a) or a.query_sequence is None or pr.query_position is None or a.is_duplicate:
                continue
            bqv = int(a.query_qualities[pr.query_position]) if a.query_qualities else 0
            if bqv < 20:
                continue
            win_counts.setdefault(p, Counter())[a.query_sequence[pr.query_position].upper()] += 1
    win_mm = {}
    for p, c in win_counts.items():
        cons, consn = c.most_common(1)[0]
        minor = {b: n for b, n in c.items() if b != cons and consn >= 10}
        if minor:
            win_mm[p] = dict(minor=minor, cons=cons, consn=consn, total=sum(c.values()))

    # per-alt-read details + fragments
    details, frags = [], {}
    for a in loc:
        if not is_primary(a) or a.query_sequence is None:
            continue
        vq = qoffset_of(a, pos0)
        if vq is None or a.query_sequence[vq].upper() != alt.upper():
            continue
        qs, bq = a.query_sequence, a.query_qualities
        nql = len(qs)
        nbq = {k: (int(bq[vq + k]) if bq is not None and 0 <= vq + k < nql else None) for k in (-2, -1, 1, 2)}
        details.append(dict(
            name=a.query_name, rev=bool(a.is_reverse), mapq=int(a.mapping_quality),
            bq=int(bq[vq]), vq=vq, qlen=nql,
            dist_start=vq, dist_end_aligned=(int(a.reference_end) - 1 - pos0) if a.reference_end else None,
            start=int(a.reference_start), ref_end=int(a.reference_end) if a.reference_end else None,
            tlen=int(a.template_length or 0), mate_start=int(a.next_reference_start or -1),
            read1=bool(a.is_read1), nm=(int(a.get_tag("NM")) if a.has_tag("NM") else None),
            cigar=a.cigarstring, nbq=nbq,
        ))
        frags.setdefault(a.query_name, []).append(bool(a.is_read1))

    # consensus ref context from high-BQ ref reads
    ctx = {}
    for col in bam.pileup(chrom, pos0 - 5, pos0 + 6, truncate=False, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        p = col.reference_pos
        c = Counter()
        for pr in col.pileups:
            a = pr.alignment
            if not is_primary(a) or a.query_sequence is None or pr.query_position is None or a.is_duplicate:
                continue
            bqv = int(a.query_qualities[pr.query_position]) if a.query_qualities else 0
            if bqv >= 30:
                c[a.query_sequence[pr.query_position].upper()] += 1
        ctx[p] = c.most_common(3)

    return dict(
        pos0=pos0,
        window_mm={("m%d" % (pos0 - p)) if p < pos0 else ("p%d" % (p - pos0)): dict(mm)
                   for p, mm in sorted(win_mm.items())},
        alt_reads=details,
        alt_fragments={k: v for k, v in frags.items()},
        n_alt_fragments=len(frags),
        fragments_with_both_mates=sum(1 for v in frags.values() if len(set(v)) == 2),
        ref_ctx=ctx,
    )


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--chrom", required=True)
    ap.add_argument("--pos", required=True, type=int)
    ap.add_argument("--ref", required=True)
    ap.add_argument("--alt", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    out = dict(chrom=a.chrom, pos0=a.pos - 1, pos=a.pos, ref=a.ref.upper(), alt=a.alt.upper(),
               pos0_ref=(a.pos - 1))
    bt = bam_access.open_tumor()
    out["tumor"] = profile(bt, a.chrom, a.pos, a.ref, a.alt)
    bt.close()
    bn = bam_access.open_normal()
    out["normal"] = profile(bn, a.chrom, a.pos, a.ref, a.alt)
    bn.close()
    with open(a.out, "w") as fh:
        json.dump(out, fh, indent=2, default=str)
    print("TUMOR window minor alleles (rel pos : cons(count) minor):")
    for k in sorted(out["tumor"]["window_mm"], key=lambda x: (x[0], int(x[1:]))):
        print(f"  {k}: {out['tumor']['window_mm'][k]}")
    print("TUMOR alt read details:")
    for d in out["tumor"]["alt_reads"]:
        print("  ", json.dumps(d))
    print("TUMOR fragments (name -> is_read1 flags):", out["tumor"]["alt_fragments"])
    print("TUMOR n_alt_fragments:", out["tumor"]["n_alt_fragments"],
          " both mates:", out["tumor"]["fragments_with_both_mates"])
    print("TUMOR ref ctx:", {("m%d" % (out["tumor"]["pos0"]-p)) if p<out["tumor"]["pos0"] else ("p%d"%(p-out["tumor"]["pos0"])) if p>out["tumor"]["pos0"] else "pos": v for p, v in sorted(out["tumor"]["ref_ctx"].items())})
    print("NORMAL window mismatches:", out["normal"]["window_mm"])
    print("NORMAL alt reads:", len(out["normal"]["alt_reads"]))
    print("NORMAL ref ctx:", {("m%d" % (out["normal"]["pos0"]-p)) if p<out["normal"]["pos0"] else ("p%d"%(p-out["normal"]["pos0"])) if p>out["normal"]["pos0"] else "pos": v for p, v in sorted(out["normal"]["ref_ctx"].items())})


if __name__ == "__main__":
    main()