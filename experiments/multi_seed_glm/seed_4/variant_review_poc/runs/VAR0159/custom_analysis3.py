#!/usr/bin/env python
"""Third view: exact CIGAR-walk comparison of each alt read vs pileup consensus,
plus the same for matched ref reads, to separate real extra mismatches from the
ALT mismatch itself (NM counts the G>T as one mismatch)."""
import os, sys, json, collections, statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import pysam, bam_access

CHROM, POS1, REF, ALT = "chr3", 188956628, "G", "T"
POS0 = POS1 - 1
BAM_ARGS = dict(stepper="nofilter", max_depth=1_000_000, min_base_quality=0,
                ignore_overlaps=False)


def pileup_counts(bam):
    lo, hi = 188956550, 188956720
    data = {}
    for col in bam.pileup(CHROM, lo, hi, **BAM_ARGS):
        if not (lo <= col.reference_pos < hi):
            continue
        c = collections.Counter()
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                c["del_or_skip"] += 1
                continue
            c[aln.query_sequence[qpos].upper()] += 1
        data[col.reference_pos] = c
    return data


def read_walk_vs_consensus(aln, counts):
    """Return list of (refpos+1, kind, qbase/None, detail)."""
    import re
    seq = aln.query_sequence
    rpos = aln.reference_start
    qpos = 0
    out = []
    if aln.cigarstring is None or counts is None:
        return out
    for op, ln in aln.cigartuples or []:
        if op in (0, 7, 8):  # M = X
            for k in range(ln):
                refbase = counts.get(rpos)
                refb = refbase.most_common(1)[0][0] if refbase else None
                qb = seq[qpos].upper() if qpos < len(seq) else None
                if refb and qb and qb != refb:
                    bq = int(aln.query_qualities[qpos]) if aln.query_qualities else None
                    is_site = (rpos == POS0)
                    out.append((rpos + 1, qb, refb + f"_cov{sum(refbase.values())}",
                                bq, is_site))
                rpos += 1
                qpos += 1
        elif op == 1:  # I
            out.append((rpos + 1, "INS" + seq[qpos:qpos + ln], "-", None, False))
            qpos += ln
        elif op in (2, 9):  # D N
            base_ref = counts.get(rpos)
            cov = sum(base_ref.values()) if base_ref else 0
            out.append((rpos + 1, f"DEL{ln}", f"cov{cov}", None, False))
            rpos += ln
        elif op == 4:  # S already trimmed? still count
            out.append((rpos, f"SOFT{ln}", "-", None, False))
            qpos += ln
        else:
            # other op: advance as pysam query/reference convention unreliable; bail
            pass
        if op in (5,):  # H no advance
            pass
    return out


def main():
    bam = bam_access.open_tumor()
    counts = pileup_counts(bam)
    # ref reads at the site: collect all alns overlapping, split by base at site
    alns_by_base = collections.defaultdict(list)
    for rpos0 in range(max(0, POS1 - 80), POS1 + 1):
        pass
    for r in bam.fetch(CHROM, POS0 - 5, POS0 + 5):
        if r.is_secondary or r.is_supplementary or r.is_duplicate or r.is_qcfail:
            continue
        if r.query_sequence is None or r.cigartuples is None:
            continue
        # find qpos of site
        rpos = r.reference_start
        qpos = 0
        site_qpos = None
        for op, ln in r.cigartuples:
            if op in (0, 7, 8):
                if rpos <= POS0 < rpos + ln:
                    site_qpos = qpos + (POS0 - rpos)
                rpos += ln; qpos += ln
            elif op == 1:
                qpos += ln
            elif op in (2, 9):
                rpos += ln
            elif op == 4:
                qpos += ln
            elif op == 3:  # N
                rpos += ln
            elif op in (5, 6):
                pass
        if site_qpos is None:
            continue
        # site covered?
        if site_qpos >= len(r.query_sequence):
            continue
        continue
    # Use pileup-based labeling instead
    site_alns = []
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, **BAM_ARGS):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            if pr.query_position is None or aln.query_sequence is None:
                continue
            b = aln.query_sequence[pr.query_position].upper()
            site_alns.append((b, aln))
    report = {"alt": [], "ref": []}
    for b, aln in site_alns:
        wl = read_walk_vs_consensus(aln, counts)
        rec = dict(qname=aln.query_name, base=b, nm=int(aln.get_tag("NM")), diffs_vs_cons=wl,
                   n_diffs_excl_site=sum(1 for d in wl if d[4] is False and not d[1].startswith(("INS", "DEL", "SOFT"))),
                   n_indel_soft=len([1 for d in wl if d[1].startswith(("INS", "DEL", "SOFT"))]))
        report["alt" if b == ALT else "ref" if b == REF else "other"].append(rec)
    # summarize ref-read diffs excluding the site
    ref_extra = [r["n_diffs_excl_site"] + r["n_indel_soft"] for r in report["ref"]]
    alt_extra = [r["n_diffs_excl_site"] + r["n_indel_soft"] for r in report["alt"]]
    print("count ref:", len(report["ref"]), "alt:", len(report["alt"]))
    print(f"ref reads: non-site diffs vs consensus: med={st.median(ref_extra)} mean={st.mean(ref_extra):.2f} dist={collections.Counter(ref_extra)}")
    print(f"alt reads: non-site diffs vs consensus: dist={collections.Counter(alt_extra)}")
    for r in report["alt"]:
        print(" ALT:", json.dumps(r, default=str))
    # list ref reads with extra diffs
    for r in report["ref"]:
        if r["n_diffs_excl_site"] + r["n_indel_soft"] > 0:
            print(f"  REF-with-extra-diff: {r['qname']} base={r['base']} nm={r['nm']} diffs={r['diffs_vs_cons']}")
    bam.close()
    with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/runs/VAR0159/custom_analysis3.json", "w") as fh:
        json.dump({k: v for k, v in report.items()}, fh, indent=2, default=str)


if __name__ == "__main__":
    main()