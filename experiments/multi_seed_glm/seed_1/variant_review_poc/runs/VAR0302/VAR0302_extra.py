"""Custom supplemental read-level analysis for VAR0302 (chr7:140125683 C>G).

Adds features beyond the shared extractor:
- full per-read detail for every read overlapping the site (tumor + normal)
- mate-pair corroboration (does the mate of an alt read also cover the site,
  and if so what base does it carry?)
- read-cycle position of the alt base (near 5'/3' end?)
- base-Q profile of alt reads (is the alt call at a local BQ dip?)
- local sequence context / homopolymer check at the site
- indel or nearby-mismatch context within +/-10bp on alt vs ref reads
"""
import sys, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import pysam
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr7", 140125683, "C", "G"
POS0 = POS - 1  # 0-based

def analyze(sample, handle):
    out = {"sample": sample, "alt_reads": [], "ref_reads_summary": {},
           "site_context": None, "nearby_alt_reads_extra": []}
    reads = [r for r in handle.fetch(CHROM, POS0, POS0 + 1)]
    pile = list(handle.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                              min_base_quality=0, max_depth=100000))
    pl = pile[0] if pile else None
    # reference/consensus context around the site from the pileup refseq
    seq = handle.get_reference_sequence if hasattr(handle, "get_reference_sequence") else None
    context = None
    try:
        fasta_seq = handle.references
    except Exception:
        fasta_seq = None
    site_ref_obs = collections.Counter()

    alt_detail = []
    qname_to_reads = collections.defaultdict(list)
    for pcol in pile:
        for pr in pcol.pileups:
            if pr.is_refskip or pr.is_del:
                continue
            qname = pr.alignment.query_name
            qpos = pr.query_position
            base = pr.alignment.query_sequence[qpos]
            bq = pr.alignment.query_qualities[qpos]
            qname_to_reads[qname].append((pr.alignment, qpos, base, bq))

    # mate corroboration: for each alt read, fetch its mate and check if mate covers site
    for aln, qpos, base, bq in [tuple(r) + (None, None) for r in []]:
        pass

    for rd in reads:
        if rd.is_unmapped or rd.is_secondary or rd.is_supplementary or rd.is_duplicate:
            continue
        if not (rd.reference_start <= POS0 < rd.reference_end if rd.reference_end else False):
            continue
        # find query position of site
        qp = rd.get_reference_positions().index(POS0) if POS0 in rd.get_reference_positions() else None
        if qp is None:
            continue
        base = rd.query_sequence[qp]
        bq = rd.query_qualities[qp]
        entry = {
            "qname": rd.query_name,
            "strand": "-" if rd.is_reverse else "+",
            "base": base, "bq": bq,
            "mapq": rd.mapping_quality,
            "read_len": rd.query_length,
            "cycle_frac": round((qp if not rd.is_reverse else (rd.query_length - 1 - qp)) / max(1, rd.query_length - 1), 3),
            "dist_to_start": qp,
            "dist_to_end": rd.query_length - 1 - qp,
            "nm": rd.get_tag("NM") if rd.has_tag("NM") else None,
            "dup": rd.is_duplicate, "proper_pair": rd.is_proper_pair,
            "mate_unmapped": rd.mate_is_unmapped,
            "mate_start": rd.next_reference_start,
            "start": rd.reference_start,
            "ins_indel_here": has_indel_at(rd, POS0),
        }
        if base == ALT:
            # mate corroboration
            mate = None
            try:
                if not rd.mate_is_unmapped and rd.next_reference_start is not None:
                    for m in handle.fetch(CHROM, rd.next_reference_start, rd.next_reference_start + 1):
                        if m.query_name == rd.query_name and m.is_read2 != rd.is_read2 and not (m.is_secondary or m.is_supplementary):
                            mate = m
                            break
            except Exception:
                mate = None
            mate_info = None
            if mate is not None and mate.reference_start <= POS0 < (mate.reference_end or mate.reference_start):
                mq = mate.get_reference_positions().index(POS0) if POS0 in mate.get_reference_positions() else None
                if mq is not None:
                    mate_info = {"covers_site": True, "base": mate.query_sequence[mq],
                                 "bq": mate.query_qualities[mq],
                                 "mapq": mate.mapping_quality}
            entry["mate_info"] = mate_info
            # local mismatch context: other mismatches vs ref on this read within +/-15bp
            entry["other_mismatches_flank15"] = count_flank_mismatches(rd, qp, 15)
            alt_detail.append(entry)
    out["alt_reads"] = alt_detail
    return out

def has_indel_at(rd, pos0):
    indels = rd.get_aligned_pairs(matches_only=False, with_seq=False)
    for p, q in indels:
        if p == pos0 and q is None:
            return "del"
        if p is None and q is not None:
            continue
    return None

def count_flank_mismatches(rd, qp, flank):
    """Count additional mismatches (other than at qp) within +/-flank of the site."""
    import hashlib
    pairs = [p for p in rd.get_aligned_pairs(with_seq=True) if p[0] is not None and p[1] is not None and p[2] is not None]
    mm = 0
    refbase_upper = lambda c: c.upper()
    for p, q, s in pairs:
        if abs(p - (rd.reference_start + qp)) > flank:
            continue
        if rd.reference_start + 0 == 0:
            pass
        # position p is reference coords already when with_seq=True? verify: get_aligned_pairs with_seq gives query pos, ref pos aligned, ref base
        if q == qp:
            continue
        if s.upper() != rd.query_sequence[q].upper():
            mm += 1
    # NOTE: get_aligned_pairs(with_seq=True) ref pos indexing should be absolute reference coords
    return mm

def count_flank_mismatches_v2(rd, qp, flank, site_pos0):
    pairs = rd.get_aligned_pairs(with_seq=True)
    mm = []
    for p, q, s in pairs:
        if p is None or q is None:
            continue
        if q == qp:
            continue
        if abs(p - site_pos0) > flank:
            continue
        if s.upper() != rd.query_sequence[q].upper():
            mm.append((p - site_pos0, rd.query_sequence[q].upper(), s.upper()))
    return mm

def main():
    report = {}
    for sample, opener in (("tumor", open_tumor), ("normal", open_normal)):
        fh = opener()
        # careful: my simpler analyze() used a buggy helper; use v2 for mismatches
        rep = analyze2(sample, fh)
        report[sample] = rep
        fh.close()
    with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0302/extra_evidence.json", "w") as f:
        json.dump(report, f, indent=2, default=str)
    print(json.dumps(report, indent=2, default=str))

def analyze2(sample, handle):
    reads = [r for r in handle.fetch(CHROM, POS0, POS0 + 1)
             if not (r.is_secondary or r.is_supplementary or r.is_duplicate or r.is_unmapped)]
    alt_detail, ref_bases = [], collections.Counter()
    for rd in reads:
        gpos = rd.get_reference_positions()
        if POS0 not in gpos_set(gpos):
            continue
        qp = gpos.index(POS0)
        base = rd.query_sequence[qp]
        bq = rd.query_qualities[qp]
        entry = {
            "qname": rd.query_name, "strand": "-" if rd.is_reverse else "+",
            "base": base, "bq": bq, "mapq": rd.mapping_quality,
            "read_len": rd.query_length,
            "cycle_frac": round((qp if not rd.is_reverse else (rd.query_length - 1 - qp)) / max(1, rd.query_length - 1), 3),
            "dist_to_start": qp, "dist_to_end": rd.query_length - 1 - qp,
            "nm": rd.get_tag("NM") if rd.has_tag("NM") else None,
            "proper_pair": rd.is_proper_pair, "start": rd.reference_start,
            "mate_start": rd.next_reference_start,
            "mate_reverse": rd.mate_is_reverse,
            "flank_mismatches_15": None,
            "mate_info": None,
        }
        if base == ALT:
            entry["flank_mismatches_15"] = count_flank_mismatches_v2(rd, qp, 15, POS0)
            mate = None
            if not rd.mate_is_unmapped:
                for m in handle.fetch(CHROM, rd.next_reference_start, rd.next_reference_start + 2):
                    if m.query_name == rd.query_name and (m.is_read2 != rd.is_read2) and not (m.is_secondary or m.is_supplementary):
                        mate = m
                        break
            if mate is not None:
                mg = mate.get_reference_positions()
                if POS0 in gpos_set(mg):
                    mq = mg.index(POS0)
                    entry["mate_info"] = {"covers_site": True, "base": mate.query_sequence[mq],
                                          "bq": mate.query_qualities[mq], "mapq": mate.mapping_quality}
            alt_detail.append(entry)
        ref_bases[base] += 1
    return {"sample": sample, "n_spanning_reads": len(reads), "base_counts": dict(ref_bases),
            "alt_reads": alt_detail}

def gpos_set(gpos):
    try:
        return set(gpos)
    except Exception:
        return set()

if __name__ == "__main__":
    main()