#!/usr/bin/env python
"""Per-read mismatch analysis vs window consensus, for alt and matched ref reads; molecule-level damage check."""
import sys, json, collections, statistics as st
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

CHROM, POS = "chr7", 150404179
POS0 = POS - 1
REF, ALT = "G", "A"
HALFW = 200

def cons_map(bam):
    m = {}
    for col in bam.pileup(CHROM, POS0 - HALFW, POS0 + HALFW + 1, truncate=False, stepper="nofilter",
                          max_depth=2000, min_base_quality=0, ignore_overlaps=False):
        b = col.pileups[0].alignment.query_sequence[col.pileups[0].query_position].upper() if col.pileups else None
        # majority properly:
        cnt = collections.Counter()
        for pr in col.pileups:
            a = pr.alignment
            if a.is_secondary or a.is_supplementary or a.is_duplicate:
                continue
            q = pr.query_position
            if q is None or a.query_sequence is None or q >= len(a.query_sequence):
                continue
            cnt[a.query_sequence[q].upper()] += 1
        if cnt:
            m[col.reference_pos] = cnt.most_common(1)[0][0]
    return m

def main():
    bt = bam_access.open_tumor()
    cm = cons_map(bt)
    print(f"consensus map for {len(cm)} positions; site cons: {cm.get(POS0)}")
    reads = []
    for a in bt.fetch(CHROM, POS0, POS0 + 1):
        reads.append(a)
    out = []
    for a in reads:
        if a.is_secondary or a.is_supplementary or a.is_duplicate:
            continue
        seq = a.query_sequence
        if not seq:
            continue
        qual = a.query_qualities
        pairs = {}
        for qp in a.get_aligned_pairs():
            q, r = qp[0], qp[1]
            if q is not None and r is not None:
                pairs[r] = q
        q_site = pairs.get(POS0)
        if q_site is None:
            continue
        base = seq[q_site].upper()
        bq = int(qual[q_site]) if qual is not None else None
        mism = []
        for r, q in pairs.items():
            c = cm.get(r)
            if c is None or q >= len(seq):
                continue
            if seq[q].upper() != c:
                # for rev reads, molecule-orientation change: expected original = comp(c), observed original = comp(seq[q]); same change type complemented
                orig_exp = c.translate(str.maketrans("ACGT", "TGCA")) if a.is_reverse else c
                orig_obs = seq[q].translate(str.maketrans("ACGT", "TGCA")) if a.is_reverse else seq[q].upper()
                mism.append((r - POS0, f"{orig_exp}>{orig_obs}",
                             int(qual[q]) if qual is not None and q < len(qual) else None))
        out.append(dict(name=a.query_name, rev=a.is_reverse, base=base, site_bq=bq, mapq=a.mapping_quality,
                        start=a.reference_start, end=a.reference_end,
                        nm=int(a.get_tag("NM")) if a.has_tag("NM") else None,
                        nmism=len(mism), mism=mism,
                        qlen=seq and len(seq) or 0))
    alts = [r for r in out if r["base"] == ALT]
    refs = [r for r in out if r["base"] == REF]
    print("\n=== ALT reads (corrected mismatches, molecule orientation) ===")
    for r in alts:
        print(json.dumps({k: r[k] for k in ("name", "rev", "site_bq", "mapq", "start", "end", "qlen", "nm", "nmism", "mism")}))
    print("\n=== REF-read mismatch distributions ===")
    nm_list = [r["nm"] for r in refs if r["nm"] is not None]
    print("ref NM: med", st.median(nm_list), "mean", round(st.mean(nm_list), 2), "max", max(nm_list))
    mm = [r["nmism"] for r in refs]
    print("ref count-mismatches-this-window: med", st.median(mm), "mean", round(st.mean(mm), 2), "max", max(mm))
    spect = collections.Counter()
    for r in refs:
        for _, m, q in r["mism"]:
            spect[m] += 1
    print("ref-read molecule-orientation mismatch spectra:", dict(spect.most_common()))
    # alt read 1 with NM=7: check its 7 mismatches types
    print("\nalt reads with extra mismatches beyond site:")
    for r in alts:
        others = [m for m in r["mism"] if m[0] != 0]
        print(f"  {r['name']} nm={r['nm']} window_mism={len(others)}: {others}")

    # Do any OTHER reads in window show >=3 mismatches of damage type? i.e., molecule-level damage examples
    dmg_reads = [(r["name"], r["nmism"]) for r in refs if r["nmism"] >= 5]
    print(f"\nref reads with >=5 window mismatches: {len(dmg_reads)}", dmg_reads[:10])
    bt.close()

main()