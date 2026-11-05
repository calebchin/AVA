#!/usr/bin/env python
"""Supplementary read-level views for VAR0100 chr16:4764292 A>G.

Extension of the extractor (own copy), uses bam_access.open_tumor()/open_normal().
Uses pileup() per-column (fetch() over wide regions fails on the remote BAM).
Views:
  A. Full per-read detail for ALT reads incl. mate support.
  B. End-distance histogram of REF reads at the site.
  C. Window mismatch scan (+/-10bp) for alt reads vs. per-column modal base.
  D. Normal: per-base counts at site (any BQ) + any non-ref reads.
"""
import sys, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

OUT = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0100/deep_view.json"
CHROM, POS1, REF, ALT = "chr16", 4764292, "A", "G"
POS0 = POS1 - 1


def primary(a):
    return not (a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail)


def column_reads(bam, pos0):
    """dict read_key -> (aln, qpos) at this single column."""
    out = {}
    for col in bam.pileup(CHROM, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != pos0:
            continue
        for pr in col.pileups:
            if pr.query_position is None:
                continue
            out[(pr.alignment.query_name, pr.alignment.reference_start)] = \
                (pr.alignment, pr.query_position)
    return out


def read_row(aln, qpos):
    qlen = aln.query_length or len(aln.query_sequence)
    return dict(
        name=aln.query_name, strand=("-" if aln.is_reverse else "+"),
        mapq=int(aln.mapping_quality),
        bq=int(aln.query_qualities[qpos]) if aln.query_qualities is not None else None,
        base=aln.query_sequence[qpos].upper(), qlen=qlen, offset=qpos,
        dist5=qpos, dist3=qlen - 1 - qpos,
        start=int(aln.reference_start), end=int(aln.reference_end),
        cigar=aln.cigarstring,
        nm=int(aln.get_tag("NM")) if aln.has_tag("NM") else None,
        softclip=sum(l for op, l in (aln.cigartuples or []) if op == 4),
        mate_start=aln.next_reference_start, mate_revid=aln.next_reference_id,
        flag=aln.flag, is_rev=bool(aln.is_reverse))


def base_counts(bam, pos0):
    cnt = collections.Counter()
    bq_by = collections.defaultdict(list)
    strand_by = collections.defaultdict(collections.Counter)
    nonref = []
    for _, (a, q) in column_reads(bam, pos0).items():
        b = a.query_sequence[q].upper()
        bq = int(a.query_qualities[q]) if a.query_qualities is not None else None
        cnt[b] += 1
        bq_by[b].append(bq)
        strand_by[b]["+" if not a.is_reverse else "-"] += 1
        if b != REF and primary(a):
            nonref.append(dict(name=a.query_name, base=b, bq=bq, mapq=int(a.mapping_quality),
                               strand=("-" if a.is_reverse else "+"),
                               start=int(a.reference_start), flag=a.flag))
    return dict(counter=dict(cnt),
                 bq_range={b: [min(v), max(v)] for b, v in bq_by.items()},
                 strands={b: dict(v) for b, v in strand_by.items()}, nonref=nonref)


def dist_hist(rows):
    return sorted(collections.Counter(
        min(r["dist5"], r["dist3"]) for r in rows).items())


def window_modal(bam, half=10):
    cols = {}
    for p in range(max(POS0 - half, 0), POS0 + half + 1):
        for _, (a, q) in column_reads(bam, p).items():
            cols.setdefault(p, []).append(a.query_sequence[q].upper())
    return {p: collections.Counter(b).most_common(1)[0][0] for p, b in cols.items()}


def window_mismatch(bam, names, half=10):
    modal = window_modal(bam, half)
    scans = {}
    for p in range(max(POS0 - half, 0), POS0 + half + 1):
        for key, (a, q) in column_reads(bam, p).items():
            if key[0] not in names:
                continue
            b = a.query_sequence[q].upper()
            if b != modal[p]:
                bq = int(a.query_qualities[q]) if a.query_qualities is not None else None
                scans.setdefault(key[0], []).append(
                    (p + 1, b, modal[p], bq, p == POS0))
    return scans, modal


def main():
    out = {}
    bt = bam_access.open_tumor()
    site_t = column_reads(bt, POS0)
    alt_t, ref_t, other_t = [], [], []
    for key, (a, q) in site_t.items():
        row = read_row(a, q)
        if row["base"] == ALT:
            alt_t.append(row)
        elif row["base"] == REF:
            ref_t.append(row)
        else:
            other_t.append(row)
    # mate support for alt reads
    for r in alt_t:
        r["mate_support"] = []
    for key, (a, q) in site_t.items():
        # mates of alt reads share query_name but different reference_start
        names = {r["name"] for r in alt_t}
        if key[0] in names and key[1] != next(r["start"] for r in alt_t if r["name"] == key[0]):
            pass
    names_alt = {r["name"]: r["start"] for r in alt_t}
    for key, (a, q) in site_t.items():
        if key[0] in names_alt and key[1] != names_alt[key[0]]:
            r = next(x for x in alt_t if x["name"] == key[0])
            r["mate_support"].append(dict(
                strand=("-" if a.is_reverse else "+"), base=a.query_sequence[q].upper(),
                bq=int(a.query_qualities[q]), mapq=int(a.mapping_quality),
                start=int(a.reference_start)))
    out["tumor_site"] = base_counts(bt, POS0)
    out["tumor_alt_reads_full"] = alt_t
    out["tumor_other_base_reads"] = other_t
    out["tumor_ref_end_dist_hist"] = dist_hist(ref_t)
    mm, modal = window_mismatch(bt, {r["name"] for r in alt_t})
    out["tumor_alt_window_mismatches"] = mm
    out["tumor_window_modal"] = {str(p + 1): b for p, b in modal.items()}
    bt.close()

    bn = bam_access.open_normal()
    out["normal_site"] = base_counts(bn, POS0)
    site_n = column_reads(bn, POS0)
    alt_n = [read_row(a, q) for (a, q) in site_n.values() if a.query_sequence[q].upper() == ALT]
    out["normal_alt_reads_full"] = alt_n
    out["normal_ref_end_dist_hist"] = dist_hist(
        [read_row(a, q) for (a, q) in site_n.values() if a.query_sequence[q].upper() == REF])
    bn.close()

    with open(OUT, "w") as fh:
        json.dump(out, fh, indent=2)
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()