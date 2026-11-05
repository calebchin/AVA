#!/usr/bin/env python
"""Custom probe for VAR0252 chr5:67282064 C>T: ref-read NM baseline, per-mismatch
maps of alt reads vs ref reads, read lengths, local mismatch context."""
import os, sys, statistics as st, collections, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access
import pysam

CHROM, POS1 = "chr5", 67282064
POS0 = POS1 - 1
REF, ALT = "C", "T"

def collect(bam, label):
    out = {"ref": [], "alt": [], "other": []}
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
                continue
            qpos = pr.query_position
            if qpos is None:
                continue
            base = aln.query_sequence[qpos].upper()
            if aln.query_qualities is None:
                bq = None
            else:
                bq = int(aln.query_qualities[qpos])
            rec = dict(name=aln.query_name, rev=aln.is_reverse, mapq=aln.mapping_quality,
                       bq=bq, qpos=qpos, qlen=aln.query_length or len(aln.query_sequence),
                       rlen=(aln.reference_end - aln.reference_start) if aln.reference_end else None,
                       ref_start=aln.reference_start, nm=None,
                       mismatch_positions=None)
            try:
                rec["nm"] = int(aln.get_tag("NM"))
            except KeyError:
                pass
            # map every mismatch within +/- 60 bp of the locus for this read
            mm = []
            rp = aln.reference_start
            qi = 0
            if aln.cigartuples:
                for op, l in aln.cigartuples:
                    if op in (0, 7, 8):
                        for k in range(l):
                            if abs(rp + k - POS0) <= 60:
                                qb = aln.query_sequence[qi + k].upper()
                                rb = bam.get_reference_sequence(CHROM, rp + k, rp + k + 1).upper() \
                                     if hasattr(bam, "get_reference_sequence") else "?"
                                if qb != rb:
                                    mm.append((rp + k, qb, rb, qi + k))
                        qi += l
                        rp += l
                    elif op == 1:
                        qi += l
                    elif op == 2:
                        if abs(rp - POS0) <= 60:
                            mm.append((rp, "DEL" + str(l) + "bp", "-", None))
                        rp += l
                    elif op == 4:
                        qi += l
                    elif op == 5:
                        pass
            rec["mismatch_positions"] = mm
            key = "alt" if base == ALT else ("ref" if base == REF else "other")
            out[key].append(rec)
    return out

def summarize(recs):
    nm = [r["nm"] for r in recs if r["nm"] is not None]
    bq = [r["bq"] for r in recs if r["bq"] is not None]
    return dict(n=len(recs), nm_median=st.median(nm) if nm else None,
                nm_list=sorted(nm), bq_median=st.median(bq) if bq else None,
                mapq_list=sorted(r["mapq"] for r in recs),
                qlen_list=sorted(set(r["qlen"] for r in recs)))

if __name__ == "__main__":
    rep = {}
    for label, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
        bam = opener()
        c = collect(bam, label)
        # reference sequence around locus (for context)
        try:
            fai = bam.get_index_statistics()  # not needed
        except Exception:
            pass
        start, end = POS0 - 40, POS1 + 40
        try:
            refseq = bam.fetch(CHROM, start, end)
            context = None
            for rd in refseq:
                pass
        except Exception:
            pass
        try:
            seq = bam.get_reference_sequence(CHROM, start - 1, end - 1).upper() \
                  if hasattr(bam, "get_reference_sequence") else None
        except Exception:
            seq = None
        rep[label] = dict(
            ref_sum=summarize(c["ref"]), alt_sum=summarize(c["alt"]),
            other_base_counter=collections.Counter(
                c2["name"] for c2 in c["other"]),
            alt_reads=c["alt"],
            local_ref_seq_minus40_plus40=(seq),
        )
        # count mismatches inside +/-60bp per ref read category
        rep[label]["ref_mm_per_read"] = sorted(len(r["mismatch_positions"]) for r in c["ref"])
        rep[label]["alt_mm_detail"] = [
            dict(name=r["name"], rev=r["rev"], qpos=r["qpos"], qlen=r["qlen"],
                 end_dist=min(r["qpos"], r["qlen"] - 1 - r["qpos"]),
                 mapq=r["mapq"], bq=r["bq"], nm=r["nm"],
                 mismatches=["%s:%s>%s" % (m[0], m[1], m[2]) for m in r["mismatch_positions"]])
            for r in c["alt"]]
        bam.close()
    print(json.dumps(rep, indent=1))