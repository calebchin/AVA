#!/usr/bin/env python
"""Custom context analysis v2 for VAR0305 (chr7:150404179 G>A): background error, damage signatures, molecule-level detail."""
import os, sys, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access
COMP = str.maketrans("ACGT", "TGCA")

def rc(s):
    return s.translate(COMP)[::-1]

CHROM, POS = "chr7", 150404179
POS0 = POS - 1
REF, ALT = "G", "A"

def main():
    bam = bam_access.open_tumor()
    # --- window mismatch/consensus profile ---
    winsize = 40
    print(f"=== tumor window +/-{winsize}bp: pos rel, consensus, depth, n_nonconsensus, err_rate, alt_count ===")
    site_cons = None
    mismatch_rows = []
    for col in bam.pileup(CHROM, POS0 - winsize, POS0 + winsize + 1, truncate=False, stepper="nofilter",
                          max_depth=1000, min_base_quality=0, ignore_overlaps=False):
        counts = collections.Counter()
        bqs = collections.defaultdict(list)
        for pr in col.pileups:
            a = pr.alignment
            if a.is_secondary or a.is_supplementary or a.is_duplicate:
                continue
            qpos = pr.query_position
            if qpos is None or a.query_sequence is None or qpos >= len(a.query_sequence):
                continue
            b = a.query_sequence[qpos].upper()
            counts[b] += 1
            if a.query_qualities is not None:
                bqs[b].append(int(a.query_qualities[qpos]))
        p = col.reference_pos
        tot = sum(counts.values())
        maj, majn = counts.most_common(1)[0]
        nonc = tot - majn
        rel = p - POS0
        marker = ""
        if p == POS0:
            site_cons = maj
            marker = "  <-- SITE"
        if tot:
            print(f"  {rel:+4d} cons={maj} d={tot} nonc={nonc} err={nonc/tot:.4f} counts={dict(counts)}"
                  f"{' minBQ_nonc=' + str(min(bqs.get(list((set(counts) - {maj}))[0], [0])) if len(counts) > 1 else '')}{marker}")
    if site_cons != REF:
        print(f"!! site consensus is {site_cons}, not ref {REF}")
    bam.close()

    # --- per-read detail ---
    bt = bam_access.open_tumor()
    rows = []
    for a in bt.fetch(CHROM, POS0, POS0 + 1):
        if a.is_secondary or a.is_supplementary or a.is_duplicate:
            continue
        seq = a.query_sequence
        if not seq:
            continue
        qual = a.query_qualities
        pairs = a.get_aligned_pairs(with_seq=True)
        idx = {q: i for i, (q, r, s) in enumerate([(q, r, s) for q, r, s in pairs]) if False}
        siteq = None
        for q, r, s in pairs:
            if q is not None and r == POS0:
                siteq = q
                break
        if siteq is None or siteq >= len(seq):
            continue
        base = seq[siteq].upper()
        bq = int(qual[siteq]) if qual is not None else None
        mism = []
        for q, r, s in pairs:
            if q is None or r is None or q >= len(seq):
                continue
            if s is None:
                continue
            sb = s.upper()
            rb = rc(sb) if a.is_reverse else sb
            if rb in "ACGT" and seq[q].upper() != rb:
                bq_ = int(qual[q]) if qual is not None and q < len(qual) else None
                mism.append((r - POS0, f"{rb}>{seq[q].upper()}", bq_))
        rows.append(dict(name=a.query_name, rev=a.is_reverse, base=base, bq=bq, mapq=a.mapping_quality,
                         start=a.reference_start, end=a.reference_end, nm=int(a.get_tag("NM")) if a.has_tag("NM") else None,
                         nmism=len(mism), mism=mism))
    alts = [r for r in rows if r["base"] == ALT]
    refs = [r for r in rows if r["base"] == REF]
    oth = [r for r in rows if r["base"] not in (REF, ALT)]
    print(f"\\n=== tumor per-read covering site: n={len(rows)} ref={len(refs)} alt={len(alts)} other={len(oth)} ===")
    print("OTHER-base reads:", [(r['name'], r['base'], r['bq'], r['rev'], r['nmism']) for r in oth])
    print("ALT reads full detail:")
    for r in alts:
        print(" ", json.dumps(r))

    # mismatch spectra
    def spectrum(rr):
        c = collections.Counter()
        d = collections.Counter()
        for r in rr:
            for _, m, q in r["mism"]:
                c[m] += 1
        return c
    print("\\nmismatch spectrum REF reads (fwd-ref orientation):", dict(spectrum(refs).most_common()))
    print("mismatch spectrum ALT reads (excl site):", dict(spectrum([r for r in alts]).most_common()))
    # deamination-type: C>T on read molecules = G>A in fwd orientation for minus reads; A>G for plus reads
    deam = 0
    for r in refs:
        for _, m, q in r["mism"]:
            if m in ("G>A", "C>T"):
                deam += 1
    tot_mism_ref = sum(r["nmism"] for r in refs)
    print(f"REF reads: total mismatches={tot_mism_ref} over ~{sum(1 for r in refs) * 150} read-bp; G>A/C>T (deamination-type)={deam}")
    # strand split of REF-read mismatches
    fwd_mism = collections.Counter()
    rev_mism = collections.Counter()
    for r in refs:
        (rev_mism if r["rev"] else fwd_mism).update(m for _, m, _ in r["mism"])
    print("REF-read mismatches by strand: fwd=", dict(fwd_mism), " rev=", dict(rev_mism))
    bt.close()

main()