#!/usr/bin/env python
"""Custom deeper per-read view for VAR0111 chr1:28190250 G>A.
Modified-copy analysis based on the shared extractor; changes:
 - capture QNAME/mate info/position-in-read for every read at the locus,
 - inspect a +/-10bp window for local mismatch context and neighboring alt bases,
 - compare alt reads' end-distance distribution to ref reads' (natural range),
 - count distinct fragments (QNAMEs), and overlap structure of read pairs.
"""
import sys, os, json, collections
import pysam

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr1", 28190250, "G", "A"
POS0 = POS1 - 1

def collect(bam):
    out = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            base = bq = None
            if qpos is not None and aln.query_sequence is not None:
                base = aln.query_sequence[qpos].upper()
                if aln.query_qualities is not None:
                    bq = int(aln.query_qualities[qpos])
            out.append(dict(
                qname=aln.query_name, base=base, bq=bq, mapq=int(aln.mapping_quality),
                rev=bool(aln.is_reverse), qpos=qpos, qlen=aln.query_length,
                ref_start=int(aln.reference_start), ref_end=int(aln.reference_end) if aln.reference_end else None,
                nm=int(aln.get_tag("NM")) if aln.has_tag("NM") else None,
                softclip=sum(l for op, l in (aln.cigartuples or []) if op == 4),
                dup=aln.is_duplicate, sec=aln.is_secondary, supp=aln.is_supplementary,
                mate_pos=aln.next_reference_start, proper=aln.is_proper_pair,
                read1=aln.is_read1, read2=aln.is_read2,
            ))
    return out

def seq_window(aln, center_pos0, win=10):
    """Reference bases observed around the locus with any mismatch positions flagged."""
    seq = aln.query_sequence
    quals = aln.query_qualities
    refpos = aln.get_reference_positions(full_length=False)
    mism = []
    for i, rp in enumerate(refpos):
        if abs(rp - center_pos0) <= win and i < len(seq):
            mism.append((rp + 1, seq[i].upper(), int(quals[i]) if quals else None))
    return mism

report = {}
for name, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    reads = collect(bam)
    prim = [r for r in reads if not (r["sec"] or r["supp"] or r["dup"])]
    alt = [r for r in prim if r["base"] == ALT]
    ref = [r for r in prim if r["base"] == REF]
    info = {}
    # fragment identity among alt reads
    qnames = collections.Counter(r["qname"] for r in alt)
    info["alt_qnames"] = dict(qnames)
    info["n_distinct_fragments"] = len(qnames)
    # same qname pairs of ref reads? overlap: two reads from same fragment both covering locus
    frag_alt = {}
    for r in alt:
        frag_alt.setdefault(r["qname"], []).append(r)
    info["alt_fragments"] = [
        {k: (r if k != "members" else None) for k in ["qname"]} | {"members": [
            {kk: rr[kk] for kk in ("rev", "read1", "read2", "bq", "mapq", "qpos", "qlen", "ref_start", "nm", "softclip")} for rr in v]}
        for q, v in frag_alt.items()]
    # end-dist distribution: alt vs ref (natural range)
    def edist(r):
        if r["qpos"] is None or r["qlen"] is None: return None
        return min(r["qpos"], r["qlen"] - 1 - r["qpos"])
    import statistics as st
    e_ref = sorted(e for e in (edist(r) for r in ref) if e is not None)
    e_alt = sorted(e for e in (edist(r) for r in alt) if e is not None)
    info["ref_end_dist"] = dict(n=len(e_ref), p10=e_ref[int(0.10*len(e_ref))] if e_ref else None,
                                med=st.median(e_ref) if e_ref else None, max=max(e_ref) if e_ref else None)
    info["alt_end_dist"] = e_alt
    info["alt_read_len"] = sorted({r["qlen"] for r in alt})
    info["alt_read_pct_into_read"] = [round((r["qpos"] / r["qlen"]), 2) for r in alt]
    # window context for alt reads: local mismatches within +/-10bp (excluding the variant itself and NM=1 baseline)
    alt_detail = []
    for r in alt:
        for aln_rec in bam.fetch(CHROM, POS0, POS0 + 1):
            if aln_rec.query_name == r["qname"] and aln_rec.is_reverse == r["rev"] and aln_rec.reference_start == r["ref_start"]:
                w = seq_window(aln_rec, POS0, 10)
                nonref = [x for x in w if not (x[0] == POS1 and x[1] == ALT) and x[1].upper() != REF and x[2] is not None]
                # count observed bases differing from expected ref 'G' in window (approx: any base != G)
                other = [x for x in w if x[1].upper() != REF]
                alt_detail.append(dict(qname=r["qname"], rev=r["rev"], bq=r["bq"], mapq=r["mapq"],
                                       window_bases=other, n_window_other_nonref=len(nonref)))
                break
    info["alt_window_check"] = alt_detail
    # ref reads: how many ref reads have NM>=2 (baseline mismatch burden)
    info["ref_nm_dist"] = dict(collections.Counter(r["nm"] for r in ref))
    info["alt_nm_dist"] = dict(collections.Counter(r["nm"] for r in alt))
    # normal: any alt reads and quality
    report[name] = info
    bam.close()

outp = os.path.join(os.path.dirname(os.path.abspath(__file__)), "custom_view_out.json")
with open(outp, "w") as f:
    json.dump(report, f, indent=1, default=str)
print(json.dumps(report, indent=1, default=str))