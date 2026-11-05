#!/usr/bin/env python
"""Custom read-level view for VAR0166 chr2:242028396 T>C (my own analysis copy).

Extra features beyond the shared extractor:
  - per-alt-read: read length, alt position within read, mate info, other mismatches
    and their positions within the read
  - mates of alt fragments overlapping the locus (independent fragment-level support)
  - position-in-read distribution of alt vs ref reads
"""
import sys, os, json
import pysam

SRC = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts"
sys.path.insert(0, SRC)
import bam_access

CHROM, POS1, REF, ALT = "chr2", 242028396, "T", "C"
POS0 = POS1 - 1


def fetch_window(bam, chrom, start, end):
    return list(bam.fetch(chrom, start, end))


def main():
    out = {"locus": f"{CHROM}:{POS1} {REF}>{ALT}"}
    for name, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
        bam = opener()
        reads = [r for r in fetch_window(bam, CHROM, POS0, POS1 + 1)
                 if not r.is_secondary and not r.is_supplementary and not r.is_duplicate]
        alt_rows, ref_rows = [], []
        info = {}
        used_names = set()
        for r in reads:
            seq = r.query_sequence
            if seq is None:
                continue
            # find alignment position of POS0 within this read
            refpos = r.reference_start
            qpos = None
            for op, l in r.cigartuples or []:
                if op in (0, 7, 8):  # M/=/X consume ref+query
                    if refpos <= POS0 < refpos + l:
                        qpos = qpos if qpos is not None else POS0 - refpos + 0
                        qpos = POS0 - refpos
                        break
                    refpos += l
                elif op in (1, 4):  # I/S consume query
                    refskip_here = False
                    refskip_here = False
                elif op == 2:
                    refpos += l
                elif op in (3, 6):
                    refpos += l
            if qpos is None:
                continue
            base = seq[qpos].upper()
            bq = int(r.query_qualities[qpos]) if r.query_qualities is not None else None
            qlen = r.query_length or len(seq)
            # mismatch positions across whole read vs reference? we don't have ref seq;
            # use NM tag and count mismatched query positions against mates instead.
            row = dict(qname=r.query_name, base=base, bq=bq, mapq=int(r.mapping_quality),
                       is_rev=r.is_reverse, read1=r.is_read1, qpos=qpos, qlen=qlen,
                       start=r.reference_start, end=r.reference_end,
                       nm=r.get_tag("NM") if r.has_tag("NM") else None,
                       mqtag=r.get_tag("MQ") if r.has_tag("MQ") else None,
                       mate_start=r.next_reference_start, mate_rev=r.mate_is_reverse,
                       cigar=r.cigarstring)
            if base == ALT:
                alt_rows.append(row)
                used_names.add(r.query_name)
            elif base == REF.upper():
                ref_rows.append(row)
        # mates of alt fragments: find mate reads (same qname)
        mate_rows = []
        for r in fetch_window(bam, CHROM, POS0 - 300, POS1 + 300):
            if r.query_name in used_names and r.is_reverse:  # the mate is the reverse read if alt reads are fwd
                mate_rows.append(dict(qname=r.query_name, base="overlaps" ,
                                      is_rev=r.is_reverse, start=r.reference_start))
        # precise: fetch mates directly
        mate_detail = []
        seen = set()
        for ar in alt_rows:
            qn = ar["qname"]
            if qn in seen:
                continue
            seen.add(qn)
            its = [x for x in bam.fetch(until_eof=False, contig=CHROM,
                                        start=max(0, POS0 - 500), end=POS1 + 500)
                   if x.query_name == qn]
            for x in its:
                seq = x.query_sequence
                covers = x.reference_start <= POS0 < (x.reference_end or 0)
                base_at = None
                if covers:
                    rp = x.reference_start
                    qp = None
                    for op, l in x.cigartuples or []:
                        if op in (0, 7, 8):
                            if rp <= POS0 < rp + l:
                                qp = POS0 - rp
                                break
                            rp += l
                        elif op == 2 or op in (3, 6):
                            rp += l
                    if qp is not None:
                        base_at = seq[qp].upper() if seq else None
                mate_detail.append(dict(qname=qn, mate_is_rev=x.is_reverse,
                                        mate_read1=x.is_read1, covers=covers,
                                        base_at_pos=base_at, mapq=int(x.mapping_quality)))
        out[name] = dict(depth=len(reads), alt_reads=alt_rows, ref_n=len(ref_rows),
                         ref_qpos_hist={}, mate_detail=mate_detail)
        # qpos histogram for ref reads (position of the ref base within its read)
        from collections import Counter
        out[name]["ref_pos_in_read"] = sorted(rr["qpos"] for rr in ref_rows)
        out[name]["alt_pos_in_read"] = sorted([rr["qpos"] for rr in alt_rows])
        out[name]["alt_frac_of_read"] = [round(rr["qpos"] / rr["qlen"], 3) for rr in alt_rows]
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "custom_view.json"), "w") as f:
        json.dump(out, f, indent=1)
    print(json.dumps(out, indent=1))


main()