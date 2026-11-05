#!/usr/bin/env python
"""Modified helper-view for VAR0327 chr5:77993444 C>G.

Copy of the shared extractor ideas; adds (read-only) extra diagnostics:
  1. NM distribution of NORMAL reads at the locus (shared extractor omits it).
  2. Per-read mismatch POSITIONS for tumor + normal reads spanning the locus
     (derived from the MD tag), to identify whether the extra mismatches
     behind NM=2 are systematic/shared across fragments.
  3. A +/-50 bp neighborhood base histogram (tumor and normal).
  4. Mate/insert info for tumor alt reads.
Purely read-level; no labels, callers, VAFs, or annotations.
"""
import json
import os
import sys
import collections

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

POS = 77993444          # 1-based
POS0 = POS - 1
REF, ALT = "C", "G"
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "evidence.json")


def fetch_reads(bam, chrom, pos0, span=0):
    out = []
    for aln in bam.fetch(chrom, pos0, pos0 + 1):
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
            continue
        # map reference pos -> query pos for this alignment
        aligned_pairs = dict(aln.get_aligned_pairs(matches_only=True, with_seq=False))
        qpos = aligned_pairs.get(pos0)
        base = bq = None
        if qpos is not None and aln.query_sequence is not None:
            base = aln.query_sequence[qpos].upper()
            bq = int(aln.query_qualities[qpos]) if aln.query_qualities is not None else None
        # mismatch positions from MD tag
        mism = []
        try:
            md = aln.get_tag("MD")
            refpos = aln.reference_start
            cur = ""
            tokens = []
            for ch in str(md):
                if ch.isdigit():
                    cur += ch
                else:
                    if cur:
                        tokens.append(("match", int(cur)))
                        cur = ""
                    tokens.append(("op", ch))
            if cur:
                tokens.append(("match", int(cur)))
            for kind, val in tokens:
                if kind == "match":
                    refpos += val
                elif val == "^":
                    continue  # deletion follows; handled by refpos not advancing
                else:
                    # val is like 'A' or 'A5T' style single letters, possibly run of letters
                    for let in val:
                        if let in "ACGTacgt":
                            mism.append(refpos)  # 0-based
                            refpos += 1
        except KeyError:
            mism = None
        # second mismatch details: which alt base, baseq, and context
        det = []
        if mism is not None:
            aligned_pairs2 = dict(aln.get_aligned_pairs(matches_only=True, with_seq=False))
            for p in mism:
                q = aligned_pairs2.get(p)
                if q is None:
                    det.append(dict(pos=p + 1, base=None, bq=None))
                    continue
                det.append(dict(
                    pos=p + 1,
                    base=aln.query_sequence[q],
                    bq=int(aln.query_qualities[q]) if aln.query_qualities is not None else None,
                )).copy()
                # distance from read end
                det[-1]["end_dist"] = min(q, aln.query_length - 1 - q)
        out.append(dict(
            qname=aln.query_name, is_rev=aln.is_reverse, mapq=aln.mapping_quality,
            base=base, bq=bq, qpos=qpos, nm=aln.get_tag("NM") if aln.has_tag("NM") else None,
            softclip=sum(l for op, l in (aln.cigartuples or []) if op == 4),
            ref_start=aln.reference_start, mism=mism, mismatch_detail=det,
            ref_end=aln.reference_end, insert=aln.template_length,
        ))
    return out


def summarize(tag, reads):
    bases = collections.Counter(r["base"] for r in reads)
    nm = collections.Counter(r["nm"] for r in reads)
    print(f"== {tag}: n={len(reads)} bases={dict(bases)} NM hist={dict(sorted(nm.items(), key=lambda x: (x[0] is None, x[0])))}")
    # mismatch position histogram
    mpos = collections.Counter()
    per_read_mism = collections.Counter()
    for r in reads:
        if r["mism"] is None:
            continue
        per_read_mism[len(r["mism"])] += 1
        for p in r["mism"]:
            mpos[p + 1] += 1
    per_read_mism[None] = sum(1 for r in reads if r["mism"] is None)
    print(f"   per-read mismatch-count hist {dict(sorted(per_read_mism.items(), key=lambda x: (x[0] is None, str(x[0]))))}")
    print(f"   mismatch positions (top 20): {mpos.most_common(20)}")
    for r in reads[:3]:
        print(f"   example read {r['qname']} rev={r['is_rev']} nm={r['nm']} base={r['base']} mism_detail={r['mismatch_detail']}")


def neighborhood(bam, chrom, pos0, half=50):
    hist = {}
    for p in bam.pileup(chrom, pos0 - half, pos0 + half + 1, stepper="nofilter",
                        max_depth=1000000, min_base_quality=0, ignore_overlaps=False):
        c = collections.Counter()
        for pr in p.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            q = pr.query_position
            base = "-" if q is None else (aln.query_sequence[q].upper() if aln.query_sequence else None)
            c[base] += 1
        hist[p.reference_pos + 1] = dict(c)
    return hist


def main():
    bt = bam_access.open_tumor()
    bn = bam_access.open_normal()
    chrom = "chr5"
    tr = fetch_reads(bt, chrom, POS0)
    nr = fetch_reads(bn, chrom, POS0)
    summarize("TUMOR", tr)
    summarize("NORMAL", nr)

    alt_tumor = [r for r in tr if r["base"] == ALT]
    print(f"\n-- tumor alt reads: {len(alt_tumor)}; reads with variant at their ONLY mismatch: "
          f"{sum(1 for r in alt_tumor if r['mismatch_detail'] and len(r['mismatch_detail']) == 1)}")
    # how many alt reads have a second mismatch, and is it at the same position?
    other = collections.Counter()
    for r in alt_tumor:
        for d in r["mismatch_detail"]:
            if d["pos"] != POS:
                other[(d["pos"], d["base"], d["bq"], d["end_dist"])] += 1
    print(f"   non-locus mismatches across tumor reads: {other.most_common(10)}")

    nr_alt = [r for r in nr if r["base"] == ALT]
    print(f"-- normal alt reads at exactly this locus: {len(nr_alt)}")
    other_n = collections.Counter()
    for r in nr:
        for d in (r["mismatch_detail"] or []):
            if d["pos"] != POS:
                other_n[(d["pos"], d["base"], d["bq"])] += 1
    print(f"   non-locus mismatches across normal reads: {other_n.most_common(10)}")

    # insert/strand sanity for tumor reads
    print("\n-- tumor read insert sizes (sample):", sorted({r["insert"] for r in tr})[:10])
    print("-- tumor ref_start span:", min(r["ref_start"] for r in tr), "-", max(r["ref_start"] for r in tr))

    nb_t = neighborhood(bt, chrom, POS0)
    nb_n = neighborhood(bn, chrom, POS0)
    print("\n-- neighborhood (tumor) where non-reference bases appear:")
    for p, c in nb_t.items():
        nc = {k: v for k, v in c.items() if k not in ("-", None)}
        if len(nc) > 1:
            print(f"   {p}: {dict(c)}")
    print("-- neighborhood (normal) where non-reference bases appear:")
    for p, c in nb_n.items():
        nc = {k: v for k, v in c.items() if k not in ("-", None)}
        if len(nc) > 1:
            print(f"   {p}: {dict(c)}")
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "extra_reads.json"), "w") as fh:
        json.dump(dict(tumor=[{k: v for k, v in r.items() if k != "mismatch_detail"} | {"mism_detail": r["mismatch_detail"]} for r in tr],
                       normal=[{k: v for k, v in r.items() if k != "mismatch_detail"} | {"mism_detail": r["mismatch_detail"]} for r in nr]), fh, indent=2)
    bt.close(); bn.close()


if __name__ == "__main__":
    main()