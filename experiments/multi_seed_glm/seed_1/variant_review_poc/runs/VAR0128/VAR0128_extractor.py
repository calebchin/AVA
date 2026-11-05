#!/usr/bin/env python
"""Modified copy of extract_pileup_features.py for VAR0128 adjudication.

Additions over the shared extractor (shared script left untouched):
  1. alt read qnames + mate info (mate start, read1/read2 flag) to test whether
     the two same-ref_start alt reads are mates of ONE fragment (i.e. only 2
     independent molecules) vs overlapping-pileup double-counting.
  2. per-alt-read mismatch details decoded from the MD tag (positions of
     mismatches relative to the variant base) to see if the NM mismatches are
     real mismatches or indels, and how close they sit to the variant.
  3. local context: counts of the alt base and other non-ref bases at +-10bp
     around the locus in tumor and normal (local noise / neighbor SNV check).
  4. strand-aware distinct-start counting for the alt reads (a mate-pair pair
     counts once as a molecule).
"""
import argparse, json, os, sys, statistics as st
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access  # open_tumor() / open_normal(); source locations encapsulated

WINDOW = 10  # bp context on each side


def md_mismatch_offsets(aln):
    """Return list of (offset_in_query_from_variant, ref_alt) for MD mismatches.

    offset measured in query bases from the variant qpos (set by caller).
    Simplistic decode: walk MD string in ref space aligned to query (no indels in MD).
    """
    try:
        md = aln.get_tag("MD")
    except KeyError:
        return None, []
    out = []
    num = ""
    ref_off = 0  # ref-space offset from alignment start
    i = 0
    md = str(md)
    while i < len(md):
        c = md[i]
        if c.isdigit():
            num += c
        else:
            ref_off += int(num) if num else 0
            num = ""
            # letters = mismatch run (e.g. 'AT'), or '^...' deletion
            j = i
            letters = ""
            while j < len(md) and md[j].isalpha() and md[j] != "^":
                letters += md[j]; j += 1
            if md[i] == "^":
                # deletion: skip to after letters
                k = i + 1
                dele = ""
                while k < len(md) and md[k].isalpha():
                    dele += md[k]; k += 1
                ref_off += len(dele)
                out.append(("del", dele, ref_off))
                i = k
                continue
            for ch in letters:
                out.append(("mm", ch, ref_off))
                ref_off += 1
            i = j
            continue
        i += 1
    ref_off += int(num) if num else 0
    return ref_off, out


def fetch_reads(bam, chrom, pos1, ref, alt):
    pos0 = pos1 - 1
    rows = []
    for col in bam.pileup(chrom, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != pos0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            if pr.query_position is None:
                continue
            base = aln.query_sequence[pr.query_position].upper()
            bq = int(aln.query_qualities[pr.query_position]) if aln.query_qualities is not None else None
            rows.append(dict(base=base, bq=bq, aln=aln, qpos=pr.query_position))
    return rows


def alt_read_details(bam, chrom, pos1, ref, alt):
    rows = fetch_reads(bam, chrom, pos1, ref, alt)
    out = []
    for r in rows:
        if r["base"] != alt:
            continue
        aln = r["aln"]
        qpos = r["qpos"]
        qlen = len(aln.query_sequence)
        # map query offset -> ref offset using cigartuples
        cig = aln.cigartuples or []
        qo, ro = 0, int(aln.reference_start)
        q2r = {}
        for op, l in cig:
            if op in (0, 7, 8):
                for k in range(l):
                    q2r[qo + k] = ro + k
                qo += l; ro += l
            elif op in (2, 3):
                ro += l
            elif op in (1, 4):
                qo += l
        var_ref = q2r.get(qpos)
        _, mms = md_mismatch_offsets(aln)
        mm_near = []
        for kind, ch, mro in mms:
            if kind != "mm":
                continue
            # distance from variant in REF space
            d = mro - var_ref if var_ref is not None else None
            # skip the variant position itself
            if d == 0:
                continue
            if d is not None and abs(d) <= 35:
                mm_near.append(dict(dref=d, altbase=ch))
        # indels vs nm: mismatch count from MD + indel lengths
        nm = None
        try:
            nm = int(aln.get_tag("NM"))
        except KeyError:
            pass
        out.append(dict(
            qname=aln.query_name, strand=("-" if aln.is_reverse else "+"),
            bq=r["bq"], mapq=int(aln.mapping_quality),
            qpos=qpos, read_len=qlen, end_dist=min(qpos, qlen - 1 - qpos),
            ref_start=int(aln.reference_start), ref_end=int(aln.reference_end),
            is_read1=bool(aln.is_read1), is_read2=bool(aln.is_read2),
            mate_start=(int(aln.next_reference_start) if aln.next_reference_start is not None else None),
            nm=nm, mismatches_near=mm_near, n_mm_near=len(mm_near),
        ))
    return out, rows


def context_counts(bam, chrom, pos1, window=WINDOW):
    """Per-position non-ref base counts in +/-window around the locus."""
    pos0 = pos1 - 1
    res = {}
    for col in bam.pileup(chrom, pos0 - window, pos0 + window + 1, truncate=False,
                          stepper="nofilter", max_depth=1_000_000, min_base_quality=0,
                          ignore_overlaps=False):
        p1 = col.reference_pos + 1
        if abs(p1 - pos1) > window:
            continue
        counts = {}
        depth = 0
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            if pr.query_position is None:
                continue
            if aln.query_sequence is None:
                continue
            b = aln.query_sequence[pr.query_position].upper()
            counts[b] = counts.get(b, 0) + 1
            depth += 1
        res[p1] = dict(depth=depth, counts=counts)
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--chrom", required=True)
    ap.add_argument("--pos", required=True, type=int)
    ap.add_argument("--ref", required=True)
    ap.add_argument("--alt", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--variant_id", default=None)
    a = ap.parse_args()
    report = dict(variant_id=a.variant_id, locus=f"{a.chrom}:{a.pos}",
                  ref=a.ref.upper(), alt=a.alt.upper(),
                  description="VAR0128 modified extractor: alt-read fragments, MD mismatch detail, context noise")

    bt = bam_access.open_tumor()
    t_details, t_rows = alt_read_details(bt, a.chrom, a.pos, a.ref, a.alt)
    t_ctx = context_counts(bt, a.chrom, a.pos)
    bt.close()
    bn = bam_access.open_normal()
    n_details, n_rows = alt_read_details(bn, a.chrom, a.pos, a.ref, a.alt)
    n_ctx = context_counts(bn, a.chrom, a.pos)
    bn.close()

    ref, alt = a.ref.upper(), a.alt.upper()

    def summarize_ctx(ctx):
        noisy = {}
        for p1, d in sorted(ctx.items()):
            nonref = {b: c for b, c in d["counts"].items() if b not in ("N",)}
            exp = ref if p1 == a.pos else None
            nonref.pop(exp, None) if exp else None
            if any(c >= 2 for b, c in nonref.items()) or (p1 != a.pos and sum(nonref.values()) > max(2, int(0.02 * d["depth"]))):
                noisy[p1] = dict(depth=d["depth"], nonref=nonref)
        return noisy

    # alt-fragment analysis: group alt reads by fragment (qname)
    frags = {}
    for r in t_details:
        frags.setdefault(r["qname"], []).append(r)
    frag_summary = []
    for qn, rs in frags.items():
        frag_summary.append(dict(qname=qn, n_reads=len(rs),
                                 strands=[r["strand"] for r in rs],
                                 ref_starts=[r["ref_start"] for r in rs],
                                 mates=[r["mate_start"] for r in rs],
                                 end_dists=[r["end_dist"] for r in rs],
                                 bqs=[r["bq"] for r in rs],
                                 nms=[r["nm"] for r in rs],
                                 mism_near=[r["mismatches_near"] for r in rs]))

    report["tumor_alt_reads"] = t_details
    report["tumor_alt_fragments"] = frag_summary
    report["n_tumor_alt_reads"] = len(t_details)
    report["n_tumor_alt_fragments"] = len(frags)
    report["normal_alt_reads"] = n_details
    report["tumor_context_noisy_positions"] = summarize_ctx(t_ctx)
    report["normal_context_noisy_positions"] = summarize_ctx(n_ctx)
    report["tumor_context_full"] = {str(p): d for p, d in sorted(t_ctx.items())}
    report["normal_context_depths"] = {str(p): d["depth"] for p, d in sorted(n_ctx.items())}

    with open(a.out, "w") as fh:
        json.dump(report, fh, indent=2)

    print(f"# VAR0128 modified extractor -> {a.out}")
    print(f"tumor alt reads: {len(t_details)}, distinct fragments (qnames): {len(frags)}")
    for r in t_details:
        print(f"  {r['qname']} strand={r['strand']} bq={r['bq']} mq={r['mapq']} end_dist={r['end_dist']} "
              f"read{1 if r['is_read1'] else 2 if r['is_read2'] else '?'} start={r['ref_start']} mate={r['mate_start']} "
              f"nm={r['nm']} mm_near={r['mismatches_near']}")
    print(f"normal alt reads: {len(n_details)}")
    print("tumor noisy-context positions (>=2 nonref or >2%):")
    for p, d in sorted(report["tumor_context_noisy_positions"].items()):
        print(f"  {p}: depth={d['depth']} nonref={d['nonref']}")
    print("normal noisy-context positions:")
    for p, d in sorted(report["normal_context_noisy_positions"].items()):
        print(f"  {p}: depth={d['depth']} nonref={d['nonref']}")


if __name__ == "__main__":
    main()