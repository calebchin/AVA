#!/usr/bin/env python
"""Custom context analysis for VAR0305 (chr7:150404179 G>A). Derived view; no verdict logic beyond evidence."""
import os, sys, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access
import pysam

CHROM, POS = "chr7", 150404179
POS0 = POS - 1
REF, ALT = "G", "A"
COMP = str.maketrans("ACGT", "TGCA")

def rc(s):
    return s.translate(COMP)[::-1]

def main():
    bt = bam_access.open_tumor()
    bn = bam_access.open_normal()

    for tag, bam in (("tumor", bt), ("normal", bn)):
        print(f"=== {tag} ===")
        reads = []
        for r in bam.fetch(CHROM, POS0 - 1, POS0 + 1):
            reads.append(r)
        print(f"reads in fetch window: {len(reads)}")

        # reference context via pileup (nofilter, both strands) in +-15bp window
        refbase_col = {}
        for col in bam.pileup(CHROM, POS0 - 20, POS0 + 20, truncate=False, stepper="nofilter",
                              max_depth=500, min_base_quality=0, ignore_overlaps=False):
            counts = collections.Counter()
            for pr in col.pileups:
                a = pr.alignment
                if a.is_secondary or a.is_supplementary or a.is_duplicate:
                    continue
                qpos = pr.query_position
                if qpos is None or a.query_sequence is None:
                    counts["-"] += 1
                    continue
                counts[a.query_sequence[qpos].upper()] += 1
            refbase_col[col.reference_pos] = counts
        # context
        ctx = []
        for p in range(POS0 - 10, POS0 + 11):
            c = refbase_col.get(p, {})
            tot = sum(v for k, v in c.items() if k != "-")
            maj = c.most_common(1)[0][0] if c else "-"
            ctx.append((p, maj, tot, c.get(ALT, 0) != maj))
        contig_mism = [x for x in ctx if (POS0 - x[0]) and x[3]]
        print("context (rel_pos, majority_base, depth):")
        for p, maj, tot, ismis in ctx:
            rel = p - POS0
            # for minus-strand orientation view show complement too
            print(f"  {rel:+4d} {maj} d={tot} misflag={ismis}")
        # mismatch rate per position in window (excluding site itself)
        tot_reads = 0
        mism_counts_by_refbase = collections.Counter()
        tot_by_refbase = collections.Counter()
        for p, maj, tot, ismis in ctx:
            if p == POS0:
                tot_reads = tot
                continue
            if tot:
                tot_by_refbase[maj] += tot
                if ismis:
                    mism_counts_by_refbase[maj] += 1
        print(f"depth at site (consensus) = {tot_reads}")
        for b in "ACGT":
            if tot_by_refbase[b]:
                print(f"reference-base {b}: {mism_counts_by_refbase[b]} non-consensus positions / {tot_by_refbase[b]} read-positions")

        # per-read detail at the site: mismatch positions in read, alt-type mismatches
        print("per-read covering the site:")
        idx = None
        rows = []
        for a in reads:
            if a.is_secondary or a.is_supplementary:
                continue
            pairs = a.get_aligned_pairs(with_seq=True)
            qpos_site = None
            for q, r, s in pairs:
                if r == POS0:
                    qpos_site = q
                    site_seq_base = s
                    break
            if qpos_site is None:
                continue
            seq = a.query_sequence
            qual = a.query_qualities
            base = seq[qpos_site].upper() if (qpos_site is not None and seq) else None
            bq = int(qual[qpos_site]) if (qpos_site is not None and qual is not None) else None
            # enumerate mismatches along read
            mism_here = []  # (refpos, readbase, refbase_in_read_orient, bq)
            for q, r, s in pairs:
                if q is None or r is None:
                    continue
                rb = rc(s.upper()) if a.is_reverse else s.upper()
                if rb in "ACGT" and seq[q].upper() != rb:
                    mism_here.append((r, seq[q].upper(), rb, int(qual[q]) if qual else None))
            rows.append(dict(qname=a.query_name, rev=a.is_reverse, base=base, bq=bq,
                             mapq=a.mapping_quality, ref_start=a.reference_start, ref_end=a.reference_end,
                             nm=int(a.get_tag("NM")) if a.has_tag("NM") else None,
                             n_mism=len(mism_here),
                             mism=[(r, f"{rb}>{seq[q].upper()}") for q, r, rb, bq_ in mism_here]))
        alts = [x for x in rows if x["base"] == ALT]
        refs = [x for x in rows if x["base"] == REF]
        print(f"primary covering site: n={len(rows)} ref={len(refs)} alt={len(alts)} other={len(rows)-len(refs)-len(alts)}")
        print("ALT reads detail:")
        for r in alts:
            print(" ", json.dumps(r))
        # mismatch-type spectrum among ref reads (forward-reference orientation)
        spect = collections.Counter()
        spect_altreads = collections.Counter()
        for r in refs:
            for _, m in r["mism"]:
                spect[m] += 1
        for r in alts:
            for _, m in r["mism"]:
                if m.startswith(f"{REF}>"):
                    continue
                spect_altreads[m] += 1
        n_ref_readpos = sum(r["n_mism"] and 0 or 0 for r in refs)
        refpos_tot = sum(1 for r in refs)
        print("mismatch spectrum among REF reads (ref>obs):", dict(spect.most_common(12)))
        print("mismatch spectrum among ALT reads excl. site:", dict(spect_altreads.most_common(12)))
        # background error rate at position among ref reads: what errors would look like
        # C>T (read orientation) deamination estimate: count G>A fwd / C>T fwd among fwd reads + etc.
        # mate-position check: do alt-read fragments span?
        print("alt fragment stats:", collections.Counter(r["ref_start"] for r in alts))

    bt.close()
    bn.close()

main()