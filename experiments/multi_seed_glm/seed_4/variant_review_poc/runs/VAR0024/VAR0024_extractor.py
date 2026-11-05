#!/usr/bin/env python
"""VAR0024 custom extractor: extends the shared extractor with
1) ref-read NM / end_dist / softclip stats (baseline to compare alt reads against),
2) read-length stats (so end_dist is interpretable),
3) per-read MISMATCH POSITION signatures for alt reads (shared mismatch patterns ->
   familial/flowcell artifact), with neighbor-context mismatch coordinates,
4) alt-read pair coordinates (is the locus covered by both mates? fragment family),
5) normal 'other'-base read detail.
Only reads the alignment files via the shared bam_access helper. No labels.

Changes vs shared script: pysam get_aligned_pairs order is (qpos, refpos, refbase);
per-read mismatch lists; ref baseline stats; read lengths; mate overlap check.
"""
import json, sys, statistics as st
from collections import Counter

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT, VARID = "chr11", 132405477, "A", "T", "VAR0024"
POS0 = POS1 - 1
OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/runs/VAR0024/custom_evidence.json"


def qpos_at(a):
    """query position covering POS0, or None."""
    for qp, rp, _ in a.get_aligned_pairs(with_seq=True):
        if rp == POS0:
            return qp
    return None


def nm(a):
    try:
        return int(a.get_tag("NM"))
    except KeyError:
        return None


def sample_report(bam):
    reads = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            reads.append(pr.alignment)
    lens = [a.query_length for a in reads if a.query_length]
    rep = dict(n_reads=len(reads), read_len_med=float(st.median(lens)),
               read_len_min=min(lens), read_len_max=max(lens))
    prim = [a for a in reads if not (a.is_secondary or a.is_supplementary
                                     or a.is_duplicate or a.is_qcfail)]
    base_reads = []
    for a in prim:
        qp = None
        for pr_i, (qp_it, rp_it, _) in enumerate(a.get_aligned_pairs(with_seq=True)):
            if rp_it == POS0 and qp_it is not None:
                qp = qp_it
                break
        if qp is None:
            continue
        b = a.query_sequence[qp].upper()
        bq = int(a.query_qualities[qp]) if a.query_qualities else None
        base_reads.append((a, b, bq, qp))
    rep["base_counts"] = dict(Counter(t[1] for t in base_reads))

    def sc(a):
        return sum(l for op, l in (a.cigartuples or []) if op == 4)

    def other_mismatch_detail(a):
        mms = []
        seq = a.query_sequence
        for qp_it, rp_it, rb in a.get_aligned_pairs(with_seq=True):
            if rp_it is None or qp_it is None or rp_it == POS0:
                continue
            r = (rb or "").upper()
            q = seq[qp_it].upper()
            if r and q != r:
                mms.append(dict(ref_pos=rp_it, refbase=r, readbase=q,
                                dist=rp_it - POS0,
                                bq=int(a.query_qualities[qp_it]) if a.query_qualities else None))
        return mms

    def row(a, b, bq, qp):
        qlen = a.query_length
        return dict(name=a.query_name, strand="-" if a.is_reverse else "+",
                    bq=bq, mapq=int(a.mapping_quality), qpos=qp, readlen=qlen,
                    end_dist=min(qp, qlen - 1 - qp), nm=nm(a), softclip=sc(a),
                    start=int(a.reference_start), isize=int(a.template_length or 0),
                    mate_pos=int(a.next_reference_start or -1),
                    mate_on_rev=bool(a.mate_is_reverse),
                    mate_same_site=abs(int(a.next_reference_start or -1) - POS0) < 400
                    and a.next_reference_name == a.reference_name)

    alt_reads = [t for t in base_reads if t[1] == ALT]
    ref_reads = [t for t in base_reads if t[1] == REF]
    oth_reads = [t for t in base_reads if t[1] not in (REF, ALT)]

    def block(tag, sel, with_mm=False):
        d = dict(count=len(sel))
        if sel:
            nmv = [x for x in (nm(a) for a, *_ in sel) if x is not None]
            eds = [(min(qp, (a.query_length - 1) - qp)) for a, _, _, qp in sel]
            d.update(nm_med=float(st.median(nmv)), nm_max=max(nmv),
                     nm_ge3=sum(1 for x in nmv if x >= 3),
                     end_dist_med=float(st.median(eds)),
                     end_dist_min=min(eds), end_dist_max=max(eds),
                     sc_any=sum(1 for a, *_ in sel if sc(a) > 0),
                     bq_med=float(st.median(t[2] for t in sel)),
                     bq_lt20=sum(1 for t in sel if t[2] is not None and t[2] < 20),
                     starts=sorted({int(a.reference_start) for a, *_ in sel}))
        if with_mm:
            d["rows"] = [row(a, b, bq, qp) for a, b, bq, qp in sel]
            d["other_mismatches"] = [dict(name=a.query_name, mms=other_mismatch_detail(a))
                                     for a, *_ in sel]
        return d

    rep["alt"] = block("alt", alt_reads, with_mm=True)
    rep["ref"] = block("ref", ref_reads)
    rep["other"] = block("other", oth_reads, with_mm=True)
    # paired support: does the mate of an alt read also cover the locus? A query name
    # appearing twice in this pileup column = mate overlaps the locus.
    name_counts = Counter(a.query_name for a in reads)
    rep["alt_names"] = [t[0].query_name for t in alt_reads]
    rep["alt_mate_overlaps_locus"] = sum(1 for t in alt_reads if name_counts[t[0].query_name] >= 2)
    # mate alignment details for alt reads
    rep["alt_mates"] = [dict(name=a.query_name, r1=a.is_read1,
                             mate_rev=bool(a.mate_is_reverse),
                             mate_pos=int(a.next_reference_start or -1))
                        for a, *_ in alt_reads]
    return rep


def main():
    report = dict(variant_id=VARID, locus=f"{CHROM}:{POS1}", ref=REF, alt=ALT)
    bt = bam_access.open_tumor()
    report["tumor"] = sample_report(bt); bt.close()
    bn = bam_access.open_normal()
    report["normal"] = sample_report(bn); bn.close()
    with open(OUT, "w") as fh:
        json.dump(report, fh, indent=2)
    slim = {}
    for k in ("tumor", "normal"):
        d = dict(report[k])
        d.pop("other_mismatches", None)
        if "rows" in d.get("alt", {}):
            pass
        slim[k] = d
    print(json.dumps(slim, indent=2)[:5000])


if __name__ == "__main__":
    main()