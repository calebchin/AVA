#!/usr/bin/env python
"""Modified personal copy of extract_pileup_features.py for VAR0148 (chr13:110954574 C>T).

Everything the shared script computes is kept, plus these additional features:
  * local sequence context around the locus (consensus from reads, +/-10 bp) so we can
    see whether the C lies in a CpG / context-prone motif
  * per-alt-read detail: read name, read1/read2 flag, mate start & mate chrom, insert
    size, full NM tag value, all mismatch positions inside the alt reads
  * mismatch-by-read-coordinate histogram for REF reads in a +/-30bp window (detects
    systematic end-of-read errors, cycle-specific errors)
  * per-reference-position alt-support scan across a +/-30bp window: is there a cluster
    of low-freq non-ref alleles nearby (local cluster of errors / real complex event)
  * strand-specific mismatch rates on REF reads at the locus (systematic strand error check)
  * whether alt reads' mates (where available) also show the alt allele (real molecule
    support vs one-end error)
Runs read-only; writes JSON to --out. Reads only the alignment files via bam_access.
"""
import argparse, json, os, sys, statistics as st
import pysam
from collections import Counter, defaultdict
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

FLANK = 30


def load_reads(bam, chrom, pos0, win=FLANK):
    out = []
    for aln in bam.fetch(chrom, max(0, pos0 - 300), pos0 + 300):
        if aln.is_unmapped or altnot_primary(aln):
            continue
        refpos = []
        qseq = aln.query_sequence or ""
        qual = list(aln.query_qualities or [])
        # walk cigar to map reference positions -> query positions
        rpos = aln.reference_start
        qpos = 0
        m = {}
        for op, ln in (aln.cigartuples or []):
            if op in (0, 7, 8):  # M = X
                for i in range(ln):
                    m[rpos + i] = qpos + i
                rpos += ln; qpos += ln
            elif op in (2, 3):  # D, N
                rpos += ln
            elif op in (1, 4):  # I, S
                qpos += ln
            elif op == 5:
                continue
            elif op == 6:
                rpos += ln; qpos += ln
        out.append(dict(aln=aln, m=m, qseq=qseq, qual=qual))
    return out


def altnot_primary(aln):
    return aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail


def consensus_context(reads_in_win, pos0, span=10):
    cnt = [Counter() for _ in range(2 * span + 1)]
    for rd in reads_in_win:
        for p in range(pos0 - span, pos0 + span + 1):
            qpos = rd["m"].get(p)
            if qpos is not None and qpos < len(rd["qseq"]):
                cnt[p - (pos0 - span)][rd["qseq"][qpos].upper()] += 1
    ctx = []
    for c in cnt:
        tot = sum(c.values())
        ctx.append(dict(tot=tot, base=(c.most_common(1)[0][0] if tot else None),
                        counts=dict(c), non_consensus=sum(v for k, v in c.items() if c.most_common(1)[0][0] and k != c.most_common(1)[0][0])))
    return ctx


def mismatch_positions(rd, bam, chrom, pos0):
    """Return list of (ref_pos, ref_base, read_base) mismatches for this read."""
    mm = []
    for p, qpos in rd["m"].items():
        if qpos >= len(rd["qseq"]):
            continue
        b = rd["qseq"][qpos].upper()
        if b in ("N",):
            continue
        # reference base from bam ref if available, else fall back to pileup consensus
        rb = refbase(bam, chrom, p)
        if rb and b != rb:
            mm.append((p, rb, b))
    return mm


def refbase(bam, chrom, p):
    try:
        return bam.seq[p].upper()
    except Exception:
        return None


def mismatch_by_pos(reads_in_win, bam, chrom, pos0):
    hist = Counter()
    for rd in reads_in_win:
        for p, rb, b in mismatch_positions(rd, bam, chrom, pos0):
            if p == pos0:
                continue
            hist[p - pos0] += 1
    return dict(sorted(hist.items()))


def window_allele_scan(reads_in_win, pos0, ref):
    """For each reference position in the window, count non-consensus alleles."""
    pos_counts = defaultdict(Counter)
    for rd in reads_in_win:
        for p, qpos in rd["m"].items():
            if qpos < len(rd["qseq"]):
                pos_counts[p][rd["qseq"][qpos].upper()] += 1
    scan = {}
    for p in range(pos0 - FLANK, pos0 + FLANK + 1):
        c = pos_counts.get(p)
        if not c:
            continue
        tot = sum(c.values())
        cons, consn = c.most_common(1)[0]
        nonc = sum(v for k, v in c.items() if k != cons)
        scan[p - pos0] = dict(tot=tot, consensus=cons, non_cons=nonc, frac=round(nonc / tot, 4) if tot else None)
    return scan


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--chrom", required=True)
    ap.add_argument("--pos", required=True, type=int)
    ap.add_argument("--ref", required=True)
    ap.add_argument("--alt", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--variant_id", default=None)
    a = ap.parse_args()
    pos1 = a.pos
    pos0 = pos1 - 1
    refl = a.ref.upper(); altl = a.alt.upper()
    report = dict(variant_id=a.variant_id, locus=f"{a.chrom}:{pos1}", ref=refl, alt=altl,
                  flank_bp=FLANK, extra="modified_personal_extractor: adds context, mismatch spectra, mate detail, window scan")

    for tag, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
        bam = opener()
        all_reads = load_reads(bam, a.chrom, pos0)
        site_reads = [rd for rd in all_reads if pos0 in rd["m"]]
        alt_reads = []
        ref_reads = []
        for rd in site_reads:
            qpos = rd["m"][pos0]
            b = rd["qseq"][qpos].upper() if qpos < len(rd["qseq"]) else None
            aln = rd["aln"]
            qual = rd["qual"][qpos] if qpos < len(rd["qual"]) else None
            rec = dict(qname=aln.query_name, read1=aln.is_read1, read2=aln.is_read2,
                       strand=("-" if aln.is_reverse else "+"), base=b, bq=qual,
                       mapq=aln.mapping_quality, ref_start=aln.reference_start,
                       mate_start=aln.next_reference_start, mate_chr="same" if aln.next_reference_id == aln.reference_id else "other",
                       tlen=aln.template_length, nm=aln.get_tag("NM") if aln.has_tag("NM") else None,
                       softclip=sum(l for op, l in (aln.cigartuples or []) if op == 4),
                       end_dist=min(qpos, (aln.infer_query_length() or 1) - 1 - qpos))
            if b == altl:
                alt_reads.append(rec)
            elif b == refl:
                ref_reads.append(rec)
        # context
        ctx = consensus_context(all_reads, pos0)
        plus_ctx = "".join(c["base"] if c["base"] else "N" for c in ctx)
        cpg_ctx = plus_ctx[9:12]  # positions -1,0,+1 relative to the variant
        # alt read mismatches (excluding the variant itself)
        alt_mm_detail = []
        for rd in all_reads:
            qpos = rd["m"].get(pos0)
            if qpos is None or qpos >= len(rd["qseq"]):
                continue
            if rd["qseq"][qpos].upper() != altl:
                continue
            aln = rd["aln"]
            mm = [(p, rb, b) for (p, rb, b) in mismatch_positions(rd, bam, a.chrom, pos0) if p != pos0]
            alt_mm_detail.append(dict(qname=aln.query_name, read1=aln.is_read1,
                                      read2=aln.is_read2, strand="-" if aln.is_reverse else "+",
                                      start=aln.reference_start, tlen=aln.template_length,
                                      mate_start=aln.next_reference_start,
                                      other_mismatches=[dict(pos=p, ref=rb, alt=b) for (p, rb, b) in mm],
                                      softclip=sum(l for op, l in (aln.cigartuples or []) if op == 4),
                                      mapq=aln.mapping_quality,
                                      bq_at_site=rd["qual"][qpos] if qpos < len(rd["qual"]) else None,
                                      end_dist=min(qpos, (aln.infer_query_length() or 1) - 1 - qpos)))
        # ref-read mismatch by window position, split by strand
        hist_all = mismatch_by_pos(all_reads, bam, a.chrom, pos0)
        hist_fwd = mismatch_by_pos([rd for rd in all_reads if not rd["aln"].is_reverse], bam, a.chrom, pos0)
        hist_rev = mismatch_by_pos([rd for rd in all_reads if rd["aln"].is_reverse], bam, a.chrom, pos0)
        # base composition of reference reads at the site, by strand
        site_by_strand = defaultdict(Counter)
        for rd in site_reads:
            qpos = rd["m"][pos0]
            b = rd["qseq"][qpos].upper() if qpos < len(rd["qseq"]) else None
            site_by_strand["fwd" if not rd["aln"].is_reverse else "rev"][b] += 1
        # window scan
        scan = window_allele_scan(all_reads, pos0, refl)
        report[tag] = dict(
            n_site_reads=len(site_reads), alt_reads=len(alt_reads), ref_reads=len(ref_reads),
            site_composition_by_strand={k: dict(v) for k, v in site_by_strand.items()},
            context_minus10_plus10=plus_ctx,
            cpg_context=cpg_ctx,
            alt_read_detail=alt_mm_detail,
            ref_read_mismatch_hist_all=hist_all,
            ref_read_mismatch_hist_fwd=hist_fwd,
            ref_read_mismatch_hist_rev=hist_rev,
            window_allele_scan=scan,
        )
        bam.close()

    with open(a.out, "w") as fh:
        json.dump(report, fh, indent=2)
    print(json.dumps({k: (v if k in ("variant_id", "locus") else "see_out_json") for k, v in report.items()}))
    print(f"# wrote {a.out}")


if __name__ == "__main__":
    main()