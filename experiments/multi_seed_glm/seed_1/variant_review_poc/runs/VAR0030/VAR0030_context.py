#!/usr/bin/env python
"""VAR0030-derived custom features (my modified copy, run in my own folder).

Additions over the shared extractor:
 1. NM distribution of REF reads at the site (background mismatch rate) vs alt reads.
 2. Per-read full mismatch profile for the 5 alt reads (which other positions mismatch).
 3. Window scan: non-reference base counts at +/-30bp around the locus in tumor and
    normal (detect a localized sequencing-error cluster vs an isolated variant).
 4. Whether the alt reads' positions cluster in one molecule family (start distance
    between alt reads) and whether ref reads with the same starts also carry errors
    (same-molecule read-position correlation).
"""
import os, sys, json, statistics as st, collections
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr1", 87671432, "A", "T"
POS0 = POS1 - 1
WIN = 30


def scan(bam, label, out):
    # pileup across the window once
    per_pos = {}          # pos -> Counter of (non-ref base -> count), plus depth
    alt_read_mism = {}    # read name -> list of (pos, base, bq) where base != REF within window
    ref_read_mism_ct = []
    for col in bam.pileup(CHROM, POS0 - WIN, POS0 + WIN + 1, stepper="nofilter",
                          max_depth=100000, min_base_quality=0, ignore_overlaps=False):
        p = col.reference_pos
        if not (0 <= p - (POS0 - WIN) < len(out["refseq_window"])):
            continue
        refb = out["refseq_window"][p - (POS0 - WIN)]
        if refb is None:
            continue
        cnt = collections.Counter()
        depth = 0
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
                continue
            q = pr.query_position
            if q is None or aln.query_sequence is None:
                continue
            b = aln.query_sequence[q].upper()
            depth += 1
            if b != refb:
                bq = int(aln.query_qualities[q]) if aln.query_qualities is not None else -1
                cnt[b] += 1
                rec = dict(sample=label, pos=p + 1, base=b, bq=bq, strand=("-" if aln.is_reverse else "+"),
                           start=int(aln.reference_start), name=aln.query_name)
                alt_read_mism.setdefault((label, aln.query_name, int(aln.reference_start)), []).append(rec)
        per_pos[p + 1] = dict(depth=depth, nonref={k: v for k, v in cnt.items()})
    out["per_pos_" + label] = per_pos
    out["mismatch_reads_" + label] = alt_read_mism


def refseq(bam, start0, end0):
    return bam.fetch(CHROM, start0, end0).query_sequence if False else \
        "".join(pysam.FastaFile is not None and [] or [])  # placeholder: compute ref from pileup consensus instead


# Build the expected reference sequence for the window from the reads themselves is
# unreliable; instead take the reference from a deeply-covered normal pileup consensus.
def main():
    bt = bam_access.open_tumor()
    bn = bam_access.open_normal()

    # Reference sequence per window position = most common base in normal (depth>=20).
    pos_bases = collections.defaultdict(collections.Counter)
    for col in bn.pileup(CHROM, POS0 - WIN, POS0 + WIN + 1, stepper="nofilter",
                         max_depth=100000, min_base_quality=0, ignore_overlaps=False):
        for pr in col.pileups:
            a = pr.alignment
            if a.is_duplicate or a.is_secondary or a.is_supplementary or a.is_qcfail:
                continue
            q = pr.query_position
            if q is not None and a.query_sequence is not None:
                pos_bases[col.reference_pos][a.query_sequence[q].upper()] += 1
    w0, w1 = POS0 - WIN, POS0 + WIN + 1
    refseq_w = []
    for p in range(w0, w1):
        c = pos_bases[p]
        refseq_w.append(c.most_common(1)[0][0] if sum(c.values()) >= 20 else None)

    out = dict(locus=f"{CHROM}:{POS1}", window=[w0 + 1, w1],
               refseq_window=refseq_w)
    scan(bt, "tumor", out)
    scan(bn, "normal", out)

    # Ref-read NM background at the focal site (tumor), plus alt reads vs ref reads NM
    def site_reads(bam):
        rows = []
        for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                              max_depth=100000, min_base_quality=0, ignore_overlaps=False):
            if col.reference_pos != POS0:
                continue
            for pr in col.pileups:
                a = pr.alignment
                if a.is_duplicate or a.is_secondary or a.is_supplementary or a.is_qcfail:
                    continue
                q = pr.query_position
                if q is None or a.query_sequence is None:
                    continue
                try:
                    nm = int(a.get_tag("NM"))
                except KeyError:
                    nm = None
                rows.append(dict(base=a.query_sequence[q].upper(),
                                 nm=nm, bq=int(a.query_qualities[q]) if a.query_qualities else -1,
                                 strand=("-" if a.is_reverse else "+"),
                                 start=int(a.reference_start), name=a.query_name))
        return rows

    trows = site_reads(bt)
    tref = [r for r in trows if r["base"] == REF]
    talt = [r for r in trows if r["base"] == ALT]
    out["tumor_ref_nm_hist"] = dict(sorted(collections.Counter(r["nm"] for r in tref).items()))
    out["tumor_alt_nm_hist"] = dict(sorted(collections.Counter(r["nm"] for r in talt).items()))
    out["tumor_alt_read_starts_sorted"] = sorted(r["start"] for r in talt)

    bt.close(); bn.close()

    # Compact summary of the window scan
    summ = {}
    for lab in ("tumor", "normal"):
        pp = out["per_pos_" + lab]
        hits = [(p, v) for p, v in sorted(pp.items())
                if v["nonref"] and sum(v["nonref"].values()) > 0]
        summ[lab] = [dict(pos=p, depth=v["depth"], nonref=v["nonref"]) for p, v in hits]
    out["window_summary"] = summ

    dump = {k: v for k, v in out.items() if k != "refseq_window"}
    for lab in ("tumor", "normal"):
        dump["mismatch_reads_" + lab] = {str(k): v for k, v in dump["mismatch_reads_" + lab].items()}
    with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0030/context_scan.json", "w") as fh:
        json.dump(dump, fh, indent=1, default=str)

    # Print human summary
    print("TUMOR ref-read NM histogram:", out["tumor_ref_nm_hist"])
    print("TUMOR alt-read NM histogram:", out["tumor_alt_nm_hist"])
    print("TUMOR alt read starts:", out["tumor_alt_read_starts_sorted"])
    for lab in ("tumor", "normal"):
        print(f"--- window non-ref hits ({lab}) ---")
        for h in summ[lab]:
            print(" pos", h["pos"], "depth", h["depth"], "nonref", h["nonref"])


main()