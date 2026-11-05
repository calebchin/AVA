#!/usr/bin/env python
"""Custom per-read dissection for VAR0159 chr3:188956628 G>T (modified extractor copy).

Adds vs the shared extractor:
  - consensus (pileup-derived) local reference, since no FASTA is available
  - per-alt-read mismatch profile vs that consensus, whole read and +/-30bp window
  - fragment-level identity via (read1/read2, start) to estimate independent molecules
  - noisy-flanking-base scan across +/-15bp in tumor and normal
"""
import os, sys, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import pysam, bam_access

CHROM, POS1, REF, ALT = "chr3", 188956628, "G", "T"
POS0 = POS1 - 1
FLANK = 15

BAM_ARGS = dict(stepper="nofilter", max_depth=1_000_000, min_base_quality=0,
                ignore_overlaps=False)


def pileup_window(bam, lo, hi):
    """yield (ref_pos, list of (aln, qpos)) excluding secondary/supp/dup/qcfail."""
    lo = max(0, lo)
    for col in bam.pileup(CHROM, lo, hi, **BAM_ARGS):
        if not (lo <= col.reference_pos < hi):
            continue
        keep = []
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                keep.append((aln, None))
                continue
            keep.append((aln, qpos))
        yield col.reference_pos, keep


def consensus_sample(bam):
    """For each position in window: ref base (top), counts, alt-like rates."""
    lo, hi = POS0 - FLANK, POS0 + FLANK + 1
    rows = []
    data = {}
    for rpos, pairs in pileup_window(bam, lo, hi):
        c = collections.Counter()
        quals = collections.defaultdict(list)
        for aln, qpos in pairs:
            if qpos is None:
                c["del_or_skip"] += 1
                continue
            base = aln.query_sequence[qpos].upper()
            c[base] += 1
            if aln.query_qualities is not None:
                quals[base].append(int(aln.query_qualities[qpos]))
        data[rpos] = (c, quals)
    # consensus = most common base
    cons = {p: c.most_common(1)[0][0] for p, (c, q) in data.items() if sum(c.values()) > 0}
    for p in sorted(data):
        c, quals = data[p]
        tot = sum(c.values())
        top = cons.get(p)
        rows.append(dict(pos=p + 1, tot=tot, counts=dict(c), ref=top))
    return rows, cons


def read_mismatch_span(aln, cons, lo, hi, label):
    """Return (nm_in_window, list of (refpos, qbase, qqual)) mismatches in [lo,hi)."""
    if aln.query_sequence is None:
        return None, []
    mm = []
    for rpos, qpos in aln.get_aligned_pairs(matches_only=True, with_seq=False):
        if rpos is None or qpos is None:
            continue
        if not (lo <= rpos < hi):
            continue
        refb = cons.get(rpos)
        if refb is None:
            continue
        qb = aln.query_sequence[qpos].upper()
        if qb != refb:
            bq = int(aln.query_qualities[qpos]) if aln.query_qualities is not None else None
            mm.append((rpos + 1, qb, bq))
    return len(mm), mm


def main():
    out = {}
    samples = {}
    for label, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
        bam = opener()
        rows, cons = consensus_sample(bam)
        site = cons.get(POS0)
        mism_by_read = {}
        alts = []
        nonref_alt_reads = []
        for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, **BAM_ARGS):
            if col.reference_pos != POS0:
                continue
            for pr in col.pileups:
                aln = pr.alignment
                if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                    continue
                qpos = pr.query_position
                if qpos is None or aln.query_sequence is None:
                    continue
                base = aln.query_sequence[qpos].upper()
                qn = aln.query_name
                is_rev = aln.is_reverse
                nm_tag = None
                try:
                    nm_tag = int(aln.get_tag("NM"))
                except KeyError:
                    pass
                nm_w, mm = read_mismatch_span(aln, cons, POS0 - 30, POS0 + 31, label)
                nm_full, mm_full = read_mismatch_span(aln, cons, aln.reference_start - 5,
                                                      aln.reference_start + aln.query_length + 5, label)
                rec = dict(qname=qn, is_rev=is_rev, mapq=aln.mapping_quality, qpos=qpos,
                           read_len=aln.query_length, start=aln.reference_start + 1,
                           end=aln.reference_end, nm_tag=nm_tag, cigar=aln.cigarstring,
                           mism_window30=nm_w, mism_window30_detail=[(p, b, q) for p, b, q in mm],
                           mism_readspan=nm_full,
                           mate=aln.next_reference_start + 1 if aln.next_reference_start >= 0 else None,
                           proper=aln.is_proper_pair, read1=aln.is_read1)
                rec["consensus_ref"] = site
                rec["alt"] = base
                if base == ALT and POS0 == (aln.reference_start + qpos):
                    alts.append(rec)
                mism_by_read.setdefault(qn, {})[POS1] = base
        frags = collections.Counter()
        for r in alts:
            if "/" in r["qname"]:
                frags[r["qname"].rsplit("/", 1)[-1] + ":" + str(r["start"])] += 1
            elif "#" in r["qname"]:
                frags[r["qname"].rsplit("#", 1)[-1] + ":" + str(r["start"])] += 1
            else:
                frags[r["qname"] + ":" + str(r["start"])] += 1
        out[label] = dict(site_consensus=site, context=rows, alt_reads=alts,
                          alt_frag_keys=dict(frags),
                          unique_frags=len(set(r["qname"].rsplit("/", 1)[0] if "/" in r["qname"]
                                               else r["qname"] for r in alts)))
        samples[label] = (bam, cons, rows)
        bam.close()

    # cross-check: does the same alt occur at same start in normal? (handled above)
    # summarize noisy flanks using tumor consensus as "ref"
    tref = out["tumor"]["site_consensus"]
    for label in ("tumor", "normal"):
        noisy = []
        for r in out[label]["context"]:
            if r["pos"] == POS1:
                continue
            c = r["counts"]
            nonref = sum(v for k, v in c.items() if k in "ACGTacgt" and k.upper() != r["ref"])
            if r["tot"] and nonref / r["tot"] > 0.05:
                noisy.append((r["pos"], r["ref"], dict(c), round(nonref / r["tot"], 3)))
        out[label]["flank_noisy_gt5pct"] = noisy

    with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/runs/VAR0159/custom_analysis.json", "w") as fh:
        json.dump(out, fh, indent=2, default=str)

    for label in ("tumor", "normal"):
        d = out[label]
        print(f"== {label}: site consensus ref={d['site_consensus']}, n_alt_reads={len(d['alt_reads'])}")
        for r in d["alt_reads"]:
            print("   ", json.dumps(r, default=str))
        print("   unique_frags:", d["unique_frags"], "frag_keys:", d["alt_frag_keys"])
        print("   noisy flanks >5%:", d["flank_noisy_gt5pct"])


if __name__ == "__main__":
    main()