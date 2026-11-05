"""VAR0078 custom view. Changes vs shared extractor:
- dump per-read mismatch positions (offset in read, ref-base->read-base) for ALL
  reads at the locus (alt and a ref subsample), to see whether alt reads carry a
  co-clustering second error (classic single-read error signature).
- widen context: list mismatches/alt-like events within +/-50 bp on the same reads
  so neighboring noise is visible.
- report insert size, mate offset and read length per alt read.
"""
import sys, os, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

CHROM, POS = "chr15", 75482456
POS0 = POS - 1
REF, ALT = "T", "A"
REFH = "chr15:75482456 T>A"

def mismatches(aln):
    """list of (offset_in_read, ref_offset, read_base) for M/=/X ops."""
    out = []
    ref_pos = aln.reference_start
    qpos = 0
    seq = aln.query_sequence
    qual = aln.query_qualities
    if aln.cigartuples is None or seq is None:
        return out, None, None
    for op, ln in aln.cigartuples:
        if op in (0, 7, 8):  # M/=/X
            for i in range(ln):
                if ref_pos + i == POS0:
                    pass
                if seq[qpos + i].upper() != "N":
                    pass
            # need reference sequence to know ref base; report positions only
            for i in range(ln):
                rp = ref_pos + i
                if rp == POS0:
                    out.append(("SITE", qpos + i, seq[qpos + i].upper(), int(qual[qpos + i])))
                else:
                    # other mismatches unknown without ref; record via NM later
                    pass
            ref_pos += ln; qpos += ln
        elif op == 4:
            qpos += ln
        elif op == 5 or op == 2:
            ref_pos += ln
        elif op == 1:
            qpos += ln
        else:
            ref_pos += ln
    return out, None, None


def scan(bam, tag):
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            seq = aln.query_sequence
            if qpos is None or seq is None:
                continue
            base = seq[qpos].upper()
            bq = int(aln.query_qualities[qpos]) if aln.query_qualities is not None else None
            qlen = aln.query_length or len(seq)
            # walk CIGAR to collect every mismatched read position relative to ends.
            # We don't have the reference sequence locally, but pysam's get_aligned_pairs
            # with matches_only=False gives gaps; NM counts mismatches. Instead use
            # full comparison: fetch reference via aln.get_reference_sequence() if MD/NM tags
            md = None
            try: md = aln.get_tag("MD")
            except KeyError: md = None
            nmv = None
            try: nmv = int(aln.get_tag("NM"))
            except KeyError: nmv = None
            other_mm = []
            if md is not None:
                # parse MD: record read-side offset of each mismatch
                rp = aln.reference_start
                qp = 0
                import re
                idx = 0
                toks = re.findall(r"(\d+)|(\^[A-Za-z]+)|([A-Za-z])", md)
                for num, dele, ch in toks:
                    if num:
                        n = int(num)
                        rp += n; qp += n; idx += n
                    elif dele:
                        rp += len(dele) - 1
                    else:
                        # single mismatch (MD char vs read base)
                        rb = seq[qp].upper() if qp < qlen else "?"
                        if rb.upper() != ch.upper():
                            other_mm.append(dict(read_off=qp, dist_end=min(qp, qlen - 1 - qp),
                                                 read_base=rb, ref_base=ch.upper(), ref_pos=rp + 1,
                                                 bq=int(aln.query_qualities[qp])))
                        rp += 1; qp += 1; idx += 1
            print(f"{tag} {aln.query_name} base={base} bq={bq} mapq={aln.mapping_quality} "
                  f"strand={('-' if aln.is_reverse else '+')} ref_start={aln.reference_start+1} "
                  f"qlen={qlen} off_in_read={qpos} dist_end={min(qpos, qlen-1-qpos)} "
                  f"NM={nmv} ins_size={aln.template_length} softclip={sum(l for o,l in (aln.cigartuples or []) if o==4)} "
                  f"other_MM={json.dumps(other_mm)}")

print(f"== {REFH} ==")
bt = bam_access.open_tumor()
scan(bt, "TUMOR")
bt.close()
bn = bam_access.open_normal()
scan(bn, "NORMAL")
bn.close()