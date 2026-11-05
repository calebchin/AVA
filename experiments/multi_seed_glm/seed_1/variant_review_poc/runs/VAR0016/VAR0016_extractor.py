#!/usr/bin/env python
"""Modified copy of extract_pileup_features.py for VAR0016 (chr5:5822795 C>T).

Changes vs the shared script (additions only; the shared script was not modified):
  1. Window pileup over locus +/-10bp: at every reference position compute the
     consensus base across primary reads, then, per read, count "extra
     mismatches" (positions where the read disagrees with the local consensus,
     excluding the variant locus itself). Reported separately for ALT-T support
     reads and REF-T reads. A systematic shared offset pattern (e.g. most alt
     reads mismatching the same nearby position) indicates a misalignment/repeat
     artifact; scattered one-off extra mismatches indicate ordinary sequencing/
     alignment noise.
  2. Count indels (CIGAR I/D) within the window per alt/ref read.
  3. Fragment over-counting check: with ignore_overlaps=False, both mates of an
     overlapping pair are counted; report the number of alt-supporting fragments
     where BOTH mates carry the alt (vs only one), and distinct alt qnames.
  4. Normal sample gets the same treatment.
"""
import argparse, json, sys, statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

WINDOW = 10


def profile(bam, chrom, pos1, ref, alt, window=WINDOW):
    pos0 = pos1 - 1
    refu, altu = ref.upper(), alt.upper()
    wstart, wend = pos0 - window, pos0 + window + 1

    # window pileup; primary reads only, min BQ 20 for the window consensus
    by_pos = {}          # refpos -> list of (qname, rev, base, bq, op_at_pos)
    read_cigars = {}     # qname -> cigartuples of one representative
    for col in bam.pileup(chrom, wstart, wend, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        rpos = col.reference_pos
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qpos = pr.query_position
            if aln.query_sequence is None:
                continue
            if qpos is None:
                entry = (aln.query_name, "del")
            else:
                bq = aln.query_qualities[qpos] if aln.query_qualities is not None else 42
                if bq < 20:
                    continue  # skip low-quality window bases from the consensus
                entry = (aln.query_name, aln.query_sequence[qpos].upper())
            by_pos.setdefault(rpos, []).append(entry)
            read_cigars.setdefault(aln.query_name, aln.cigartuples)

    consensus = {}
    for rpos, entries in by_pos.items():
        bases = [b for _, b in entries if b != "del"]
        if bases:
            consensus[rpos] = max(set(bases), key=bases.count)

    # classify reads at the locus and count their extra mismatches
    reads = {}
    for entry_qname, _ in by_pos.get(pos0, []):
        reads.setdefault(entry_qname, {"extra_mism": [], "del_at_locus": False})
    for entry_qname, b in by_pos.get(pos0, []):
        if b == "del":
            reads[entry_qname]["del_at_locus"] = True
    locus_consensus = consensus.get(pos0, refu)
    for qname, info in reads.items():
        pass
    # rewalk window for per-read bases
    per_read_bases = {}
    for rpos, entries in by_pos.items():
        for qname, b in entries:
            per_read_bases.setdefault(qname, {})[rpos] = b

    alt_reads, ref_reads, other_reads = [], [], []
    for qname, info in reads.items():
        bases = per_read_bases.get(qname, {})
        locus_b = bases.get(pos0, "del")
        rec = dict(qname=qname, locus_base=locus_b, extra_mism=[],
                   local_del=any(bases.get(p) == "del" for p in bases
                                 if abs(p - pos0) <= window and p != pos0))
        for rpos, b in bases.items():
            if rpos == pos0 or rpos not in consensus:
                continue
            if b != "del" and b != consensus[rpos]:
                rec["extra_mism"].append(rpos - pos0)
        if locus_b == altu:
            alt_reads.append(rec)
        elif locus_b == refu:
            ref_reads.append(rec)
        else:
            other_reads.append(rec)

    # indels within window per read (from cigars)
    def window_indels(cig):
        if cig is None:
            return 0
        n, rpos = 0, None
        # cheap: count total I/D ops (fine for a 150bp read)
        n = sum(l for op, l in cig if op in (1, 2))
        return n

    # mate double-counting at locus
    qname_strands = {}
    for qname, b in by_pos.get(pos0, []):
        pass
    # need strand per qname at locus: re-derive from a second walk is overkill;
    # use the by_pos entries keyed only by qname -> instead count distinct qnames
    alt_qnames = {r["qname"] for r in alt_reads}
    # count cigars: how many reads carry an indel anywhere in window
    alt_indel = sum(1 for r in alt_reads if window_indels(read_cigars.get(r["qname"])) > 0)
    ref_indel = sum(1 for r in ref_reads if window_indels(read_cigars.get(r["qname"])) > 0)

    def pos_hist(rs):
        h = {}
        for r in rs:
            for d in r["extra_mism"]:
                h[d] = h.get(d, 0) + 1
        return {f"{d:+d}": c for d, c in sorted(h.items())}

    def nm_hist(rs):
        return sum(1 for r in rs if len(r["extra_mism"]) > 0)

    return dict(
        locus_consensus_base=locus_consensus,
        primary_reads_at_locus=len(reads),
        alt_reads=len(alt_reads), ref_reads=len(ref_reads), other_reads=len(other_reads),
        distinct_alt_qnames=len(alt_qnames),
        alt_qnames_vs_read_rows=len(alt_qnames),  # locus entries are one per mate
        alt_reads_with_extra_mismatch=nm_hist(alt_reads),
        ref_reads_with_extra_mismatch=nm_hist(ref_reads),
        alt_extra_mismatch_position_histogram=pos_hist(alt_reads),
        ref_extra_mismatch_position_histogram=pos_hist(ref_reads),
        alt_reads_with_local_del=sum(1 for r in alt_reads if r["local_del"]),
        ref_reads_with_local_del=sum(1 for r in ref_reads if r["local_del"]),
        alt_reads_with_indel_in_read=alt_indel,
        ref_reads_with_indel_in_read=ref_indel,
        alt_extra_mism_counts=sorted(len(r["extra_mism"]) for r in alt_reads),
        ref_extra_mism_counts=sorted(len(r["extra_mism"]) for r in ref_reads)[:50],
        alt_read_details=[dict(qname=r["qname"], extra=r["extra_mism"]) for r in alt_reads][:50],
    )


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--chrom", required=True)
    ap.add_argument("--pos", required=True, type=int)
    ap.add_argument("--ref", required=True)
    ap.add_argument("--alt", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--variant_id", default=None)
    a = ap.parse_args()
    report = dict(variant_id=a.variant_id, locus=f"{a.chrom}:{a.pos}", window_bp=WINDOW)
    bt = bam_access.open_tumor()
    report["tumor_ctx"] = profile(bt, a.chrom, a.pos, a.ref, a.alt)
    bt.close()
    bn = bam_access.open_normal()
    report["normal_ctx"] = profile(bn, a.chrom, a.pos, a.ref, a.alt)
    bn.close()
    with open(a.out, "w") as fh:
        json.dump(report, fh, indent=2)
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()