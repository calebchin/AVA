#!/usr/bin/env python
"""Modified extractor copy for VAR0033 (chr10:129752541 C>T).

Changes vs the shared script (pure additions on top of the base features):
  1. Ref-read BASELINE distributions: NM median/max, end_dist frac<=10/<=30,
     ref-read mapq<20, ref-read is_read1/is_read2 split, so alt-read NM and
     end-distance can be compared against the site's own baseline.
  2. Fragment-level evidence for each alt read: read1/read2, mate MAPQ, insert
     size, read length, query offset, and whether the same fragment's other read
     ALSO covers the locus and what base it carries (mate-REF over the alt base
     = read-end / strand-specific error evidence; mate-ALT confirms the allele).
  3. Neighborhood window (+/-25 bp): per-strand mismatch burden at each position
     (noise floor around the locus, and C->A oxidized-guanine / C->T aging
     context).
"""
import json, sys
from collections import Counter
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr10", 129752541, "C", "T"
POS0 = POS1 - 1
WIN = 25
OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0033/evidence.json"


def agg(vals):
    vals = [v for v in vals if v is not None]
    if not vals:
        return dict(n=0)
    import statistics as st
    return dict(n=len(vals), mean=round(float(st.mean(vals)), 3),
                median=round(float(st.median(vals)), 3),
                min=float(min(vals)), max=float(max(vals)))


def softclip(aln):
    if aln.cigartuples is None:
        return 0
    return sum(l for op, l in aln.cigartuples if op == 4)


def collect(bam):
    reads = []
    for aln in bam.fetch(CHROM, POS0 - WIN, POS0 + 1 + WIN):
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
            continue
        try:
            nm = int(aln.get_tag("NM"))
        except KeyError:
            nm = None
        covers = bool(aln.reference_end) and aln.reference_start <= POS0 < (aln.reference_end or 0)
        base = bq = qpos = None
        if covers and aln.query_sequence is not None:
            for qp, rp in aln.get_aligned_pairs(matches_only=True):
                if rp == POS0:
                    qpos = qp
                    break
            if qpos is not None:
                base = aln.query_sequence[qpos].upper()
                if aln.query_qualities is not None:
                    bq = int(aln.query_qualities[qpos])
        try:
            mq_mate = int(aln.get_tag("MQ"))
        except KeyError:
            mq_mate = None
        reads.append(dict(
            name=aln.query_name, ref_start=int(aln.reference_start),
            is_rev=bool(aln.is_reverse), read1=bool(aln.is_read1),
            read2=bool(aln.is_read2), mapq=int(aln.mapping_quality), bq=bq,
            base=base, qpos=qpos, end_dist=(min(qpos, (aln.query_length or 0) - 1 - qpos)
                                            if qpos is not None else None),
            nm=nm, softclip=softclip(aln), proper=aln.is_proper_pair,
            mate_ref=int(aln.next_reference_start) if aln.next_reference_start >= 0 else None,
            mate_mq=mq_mate, insert=aln.template_length, read_len=aln.query_length,
            covers=covers))
    return reads


def profile(reads):
    at_site = [r for r in reads if r["covers"] and r["base"] is not None]
    ref_r = [r for r in at_site if r["base"] == REF]
    alt_r = [r for r in at_site if r["base"] == ALT]
    oth_r = [r for r in at_site if r["base"] not in (REF, ALT)]
    ed_alts = [r["end_dist"] for r in alt_r if r["end_dist"] is not None]
    ed_refs = [r["end_dist"] for r in ref_r if r["end_dist"] is not None]
    names_alt = {r["name"] for r in alt_r}
    mate_ev = []
    for r in alt_r:
        frags = [m for m in reads if m["name"] == r["name"] and m["covers"] and
                 m is not r]
        mate_ev.append(dict(name=r["name"], mate_bases=[
            dict(base=m["base"], bq=m["bq"], mapq=m["mapq"],
                 strand=("rev" if m["is_rev"] else "fwd"), read1=m["read1"]) for m in frags]))
    return dict(
        depth=len(at_site), ref=len(ref_r), alt=len(alt_r), other=len(oth_r),
        vaf=round(len(alt_r) / max(1, len(ref_r) + len(alt_r)), 4),
        alt_strand_fwd=sum(1 for r in alt_r if not r["is_rev"]),
        alt_strand_rev=sum(1 for r in alt_r if r["is_rev"]),
        ref_strand_fwd=sum(1 for r in ref_r if not r["is_rev"]),
        ref_strand_rev=sum(1 for r in ref_r if r["is_rev"]),
        alt_baseq=agg([r["bq"] for r in alt_r]),
        alt_mapq=agg([r["mapq"] for r in alt_r]),
        alt_nm=agg([r["nm"] for r in alt_r]),
        ref_nm=agg([r["nm"] for r in ref_r]),
        alt_end_dist=agg(ed_alts), ref_end_dist=agg(ed_refs),
        ref_frac_end30=round(sum(1 for d in ed_refs if d <= 30) / len(ed_refs), 3) if ed_refs else None,
        ref_frac_end10=round(sum(1 for d in ed_refs if d <= 10) / len(ed_refs), 3) if ed_refs else None,
        ref_mapq_lt20=sum(1 for r in ref_r if r["mapq"] < 20),
        ref_read1=sum(1 for r in ref_r if r["read1"]),
        ref_read2=sum(1 for r in ref_r if r["read2"]),
        alt_read1=sum(1 for r in alt_r if r["read1"]),
        alt_read2=sum(1 for r in alt_r if r["read2"]),
        alt_insert=agg([r["insert"] for r in alt_r]),
        alt_softclipped=sum(1 for r in alt_r if r["softclip"] > 0),
        alt_distinct_starts=len({r["ref_start"] for r in alt_r}),
        alt_detail=[
            dict(name=r["name"], strand=("-" if r["is_rev"] else "+"), read1=r["read1"],
                 bq=r["bq"], mapq=r["mapq"], end_dist=r["end_dist"], qpos=r["qpos"],
                 read_len=r["read_len"], nm=r["nm"], softclip=r["softclip"],
                 ref_start=r["ref_start"], mate_ref=r["mate_ref"], mate_mq=r["mate_mq"],
                 insert=r["insert"]) for r in alt_r],
        alt_mate_evidence=mate_ev,
        alt_names=list(names_alt))


def neighborhood(bam):
    """Single pass over the window: per-position base counts split by read strand.
    The reference base at each position is taken as the modal base (reads are
    >95% ref at these depths); full per-base counts are kept for inspection."""
    nb = []
    counts = {p: (Counter(), Counter()) for p in range(POS0 - WIN, POS0 + WIN + 1)}
    for aln in bam.fetch(CHROM, POS0 - WIN, POS0 + 1 + WIN):
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
            continue
        if aln.query_sequence is None:
            continue
        for qp, rp in aln.get_aligned_pairs(matches_only=True):
            if rp in counts:
                b = aln.query_sequence[qp].upper()
                side = counts[rp][1] if aln.is_reverse else counts[rp][0]
                side[b] += 1
    for p in range(POS0 - WIN, POS0 + WIN + 1):
        fwd, rev = counts[p]
        tot = sum(fwd.values()) + sum(rev.values())
        if tot == 0:
            continue
        allc = fwd + rev
        rb = allc.most_common(1)[0][0]
        nb.append(dict(pos=p + 1, ref=rb, depth=tot,
                       fwd_mis=sum(v for k, v in fwd.items() if k != rb),
                       rev_mis=sum(v for k, v in rev.items() if k != rb),
                       fwd_detail=dict(fwd), rev_detail=dict(rev)))
    return nb


def main():
    with open(OUT) as fh:
        report = json.load(fh)  # base extractor output already written; keep untouched
    report["custom"] = dict(
        note="modified extractor copy: site baselines, mate evidence, read1/read2 split, +/-25bp neighborhood mismatch burden")
    for label, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
        bam = opener()
        reads = collect(bam)
        rep = profile(reads)
        nb = neighborhood(bam)
        rep["neighborhood"] = [n for n in nb if n["pos"] != POS1]
        report["custom"][label] = rep
        bam.close()
        print(f"== {label.upper()} custom: depth={rep['depth']} ref={rep['ref']} alt={rep['alt']} other={rep['other']} vaf={rep['vaf']}")
        print(f"   alt strands f/r={rep['alt_strand_fwd']}/{rep['alt_strand_rev']}  ref strands f/r={rep['ref_strand_fwd']}/{rep['ref_strand_rev']}")
        print(f"   altNM={rep['alt_nm']}  refNM={rep['ref_nm']}")
        print(f"   altEndDist={rep['alt_end_dist']}  refEndDist={rep['ref_end_dist']} refFracEnd30={rep['ref_frac_end30']} refFracEnd10={rep['ref_frac_end10']}")
        print(f"   read1/read2 ref {rep['ref_read1']}/{rep['ref_read2']}  alt {rep['alt_read1']}/{rep['alt_read2']}  altDistinctStarts={rep['alt_distinct_starts']}/{rep['alt']}")
        print("   ALT READS:")
        for d in rep["alt_detail"]:
            print(f"     {d['name']} {d['strand']} r1={d['read1']} bq={d['bq']} mq={d['mapq']} endDist={d['end_dist']} qpos={d['qpos']}/{d['read_len']} nm={d['nm']} sc={d['softclip']} start={d['ref_start']} mateMQ={d['mate_mq']} ins={d['insert']}")
        print("   MATE EVIDENCE (other read of the same fragment overlapping the locus):")
        for m in rep["alt_mate_evidence"]:
            print(f"     {m['name']}: {m['mate_bases']}")
        hot = [n for n in rep["neighborhood"] if n["fwd_mis"] + n["rev_mis"] >= 3]
        print(f"   neighborhood(+/-25bp) positions with >=3 total mismatches: [(pos,fwd,rev)]=[{[(n['pos'], n['fwd_mis'], n['rev_mis']) for n in hot]}]")
        print(f"   neighborhood alt-mismatch totals: fwd={sum(n['fwd_mis'] for n in rep['neighborhood'])} rev={sum(n['rev_mis'] for n in rep['neighborhood'])}")
    with open(OUT, "w") as fh:
        json.dump(report, fh, indent=2)
    print(f"written: {OUT}")


if __name__ == "__main__":
    main()