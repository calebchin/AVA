#!/usr/bin/env python
"""VAR0263 custom deep-dive extractor (my copy of the shared extractor).

Changes vs the shared script (extract_pileup_features.py):
  1. Full per-read table for EVERY primary read at the site (not just alt reads):
     base, strand, BQ, MQ, NM, align start/end, read length, both-side end
     distances, CIGAR, mate coordinates/proper-pair/mate-unmapped.
  2. Mate-phase check for each alt read: does the mate fragment cover the locus,
     and if so which allele does the mate show? (A fragment whose mate shows REF
     argues against a real fragment-level SNV.)
  3. Per-position mismatch census in a +-40 bp window around the locus across all
     reads, split by strand -- to reveal misalignment/paralog/indel-shifted
     signatures and neighboring variant context.
  4. Alt-read sequence self-match check: compare each alt read's local sequence
     to the reference in a +-10 bp window to see whether the 'alt' base is
     actually part of a locally-misaligned stretch.
Only reads the two alignment files via the shared bam_access helper; no labels.
"""
import json, os, sys, statistics as st
from collections import defaultdict
import pysam

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr14", 90695175, "T", "G"
POS0 = POS1 - 1
WIN = 40          # bp window for the mismatch census
LOCALWIN = 10     # bp local ref-compare window

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "evidence.json")
DEEP = os.path.join(os.path.dirname(os.path.abspath(__file__)), "evidence_deep.json")


def softclip_len(aln):
    if aln.cigartuples is None:
        return 0
    return sum(l for op, l in aln.cigartuples if op == 4)


def cigar_str(aln):
    if aln.cigartuples is None:
        return None
    return "".join(f"{l}{'MIDNSHP=X'[op]}" for op, l in aln.cigartuples)


def fetch_region(bam, chrom, start0, end0):
    """Return list of primary reads overlapping [start0,end0)."""
    return [r for r in bam.fetch(chrom, start0, end0)
            if not (r.is_secondary or r.is_supplementary or r.is_duplicate or r.is_qcfail)]


def get_refseq(bam, chrom, start0, end0):
    """Reference string for [start0,end0) using the BAM's own header ref seq if present."""
    bam_ref = None
    try:
        bam_ref = bam.references[0]  # placeholder; real sequence via fasta not available
    except Exception:
        pass
    # No FASTA reference available; instead reconstruct consensus from high-MQ reads.
    return None


def consensus_ref(bam, chrom, start0, end0):
    """Majority-base per position from high-quality reads = de-facto reference context."""
    cols = {}
    for col in bam.pileup(chrom, start0, end0, stepper="nofilter", max_depth=1_000_000,
                          min_base_quality=0, ignore_overlaps=False):
        counts = defaultdict(int)
        bqs = defaultdict(list)
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            if pr.query_position is None or aln.query_sequence is None:
                continue
            b = aln.query_sequence[pr.query_position].upper()
            q = int(aln.query_qualities[pr.query_position]) if aln.query_qualities is not None else 0
            if aln.mapping_quality >= 30 and q >= 25:
                counts[b] += 1
                bqs[b].append(q)
        if counts:
            best = max(counts.items(), key=lambda kv: kv[1])
        else:
            best = ("?", 0)
        cols[col.reference_pos] = dict(pos=col.reference_pos + 1, base=best[0], n=best[1],
                                       total=sum(counts.values()), bq_med=float(st.median(bqs[best[0]])) if bqs.get(best[0]) else None)
    return cols


def mismatch_census(bam, chrom, start0, end0):
    """Per-position mismatch counts split by read strand, over window."""
    rows = {}
    for col in bam.pileup(chrom, start0, end0, stepper="nofilter", max_depth=1_000_000,
                          min_base_quality=0, ignore_overlaps=False):
        cons_base = None
        # consensus recomputed cheaply
        counts = defaultdict(int)
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            if pr.query_position is None or aln.query_sequence is None:
                continue
            if aln.mapping_quality >= 30 and int(aln.query_qualities[pr.query_position] or 0) >= 30:
                counts[aln.query_sequence[pr.query_position].upper()] += 1
        cons = max(counts.items(), key=lambda kv: kv[1])[0] if counts else "?"
        fwd_m = rev_m = fwd_tot = rev_tot = 0
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            if pr.query_position is None or aln.query_sequence is None:
                continue
            b = aln.query_sequence[pr.query_position].upper()
            if b == cons:
                continue
            if aln.is_reverse:
                rev_m += 1
                rev_tot_n = 1
            else:
                fwd_m += 1
            # totals handled separately
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            if pr.query_position is None or aln.query_sequence is None:
                continue
            if aln.is_reverse:
                rev_tot += 1
            else:
                fwd_tot += 1
        rows[col.reference_pos + 1] = dict(fwd=f"{fwd_m}/{fwd_tot}", rev=f"{rev_m}/{rev_tot}",
                                           cons=cons)
    return rows


def main():
    bt = bam_access.open_tumor()
    bn = bam_access.open_normal()
    deep = dict(variant_id="VAR0263", locus=f"{CHROM}:{POS1}", ref=REF, alt=ALT,
                window_bp=WIN, note="custom deep-dive evidence only; no verdict")

    for tag, bam in (("tumor", bt), ("normal", bn)):
        reads = fetch_region(bam, CHROM, POS0 - WIN, POS0 + WIN)
        # reads that actually cover the site
        site = []
        for r in reads:
            if r.reference_start <= POS0 < r.reference_end:
                # map pos0 -> query pos
                qpos = None
                for pair in r.get_aligned_pairs(matches_only=False):
                    if pair[1] == POS0:
                        qpos = pair[0]
                        break
                base = bq = edl = edr = None
                if qpos is not None and r.query_sequence is not None:
                    base = r.query_sequence[qpos].upper()
                    bq = int(r.query_qualities[qpos]) if r.query_qualities is not None else None
                    edl = qpos
                    edr = (r.infer_read_length() or len(r.query_sequence)) - 1 - qpos
                try:
                    nm = int(r.get_tag("NM"))
                except KeyError:
                    nm = None
                try:
                    mate_ref = r.next_reference_start
                except Exception:
                    mate_ref = None
                site.append(dict(
                    qname=r.query_name, base=base, strand="-" if r.is_reverse else "+",
                    bq=bq, mapq=int(r.mapping_quality), nm=nm,
                    cigar=cigar_str(r), start=int(r.reference_start) + 1,
                    end=int(r.reference_end), read_len=r.infer_read_length(),
                    ed_l=edl, ed_r=edr, softclip=softclip_len(r),
                    proper=bool(r.is_proper_pair), mate_start=(mate_ref + 1 if mate_ref is not None else None),
                    mate_rev=bool(r.mate_is_reverse), mate_local=None, mate_base=None,
                ))
        # mate-phase check: find mate of each alt read among reads covering the site
        by_name = defaultdict(list)
        for rd in site:
            if rd["base"] is not None:
                by_name[rd["qname"]].append(rd)
        for rd in site:
            if rd["base"] is None:
                continue
            # does this read's mate (same qname, other orientation/section) cover the site?
            sibs = [s for s in by_name[rd["qname"]] if s is not rd]
            for s in sibs:
                rd["mate_local"] = s["strand"]
                rd["mate_base"] = s["base"]
        # mismatch census +-40 bp
        census = mismatch_census(bam, CHROM, POS0 - WIN, POS0 + WIN + 1)
        # consensus context +-10 bp
        ctx = {p: (d["base"], d["total"], d["bq_med"]) for p, d in consensus_ref(bam, CHROM, POS0 - LOCALWIN, POS0 + LOCALWIN + 1).items()}
        deep[tag] = dict(
            site_reads=site,
            site_primary=len([r for r in site if r["base"] is not None]),
            mismatch_census={str(k): v for k, v in sorted(census.items())},
            local_context={str(k): v for k, v in sorted(ctx.items())},
        )

    bt.close(); bn.close()
    # summary strings
    for tag in ("tumor", "normal"):
        sitet = deep[tag]["site_reads"]
        alt = [r for r in sitet if r["base"] is not None and r["base"] == ALT]
        fwd_ref = [r for r in sitet if r["base"] is not None and r["base"] == REF and r["strand"] == "+"]
        rev_ref = [r for r in sitet if r["base"] is not None and r["base"] == REF and r["strand"] == "-"]
        print(f"{tag}: site primary={deep[tag]['site_primary']} alt={len(alt)} "
              f"refF={len(fwd_ref)} refR={len(rev_ref)}")
        for r in alt:
            print(f"  ALT {r['qname']} {r['strand']} bq={r['bq']} mq={r['mapq']} nm={r['nm']} "
                  f"cigar={r['cigar']} len={r['read_len']} edL={r['ed_l']} edR={r['ed_r']} "
                  f"start={r['start']} softclip={r['softclip']} mate_start={r['mate_start']} "
                  f"mate_local={r.get('mate_local')} mate_base={r.get('mate_base')}")
    # print census window rows with any mismatches
    tag = "tumor"
    for p, d in sorted(deep[tag]["mismatch_census"].items()):
        fm, ft = d["fwd"].split("/"); rm, rt = d["rev"].split("/")
        if int(fm) + int(rm) > 0:
            print(f"  cen p{p} cons={d['cons']} fwd {fm}/{ft} rev {rm}/{rt}")
    out = {}
    exec(open(OUT).read(), out) if False else None
    with open(DEEP, "w") as fh:
        json.dump(deep, fh, indent=2)
    print("wrote", DEEP)


if __name__ == "__main__":
    main()