"""Modified extractor copy for VAR0043 (chr12:13849848 C>G).

Base extractor run unchanged via the shared script; this copy computes ADDITIONAL
derived features and merges them into the existing evidence.json under "derived".
Changes vs the shared script:
  1. Baseline end-distance distribution for REF-supporting reads (tumor + normal),
     so the alt reads' end-distance can be judged against the local ref baseline.
  2. Fractional position of the variant base within each read (0=5' end, 1=3' end)
     for both ref and alt reads, to test read-position-specific error clustering.
  3. Alt-read fragment-template-length (TLEN) diversity, to confirm independent
     fragments rather than a duplicate stack.
  4. BQ>=20 neighbor-context pileup at pos-4..pos+4 in both samples, to rule out a
     local damage/misalignment cluster and confirm reference purity around the site.
"""
import sys, statistics, json
from collections import Counter

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access
try:
    from scipy.stats import fisher_exact
except ImportError:
    fisher_exact = None

CHROM, POS, REF, ALT = "chr12", 13849848, "C", "G"
P0 = POS - 1
EVIDENCE = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0043/evidence.json"


def describe(handle, label):
    n_alt = n_ref = n_other = n_gap = 0
    ref_end = []
    ref_frac = []
    alt_frac = []
    alt_bq = []
    tlen_counter = Counter()
    for read in handle.fetch(CHROM, P0, P0 + 1):
        if read.is_unmapped or read.is_secondary or read.is_supplementary:
            continue  # duplicates intentionally INCLUDED here (see dedup-sensitive view below)
        full = read.get_reference_positions(full_length=True)
        if P0 not in full:
            n_gap += 1
            continue
        qoff = full.index(P0)
        seq = read.query_sequence
        qual = read.query_qualities
        alen = len(seq)
        b = seq[qoff]
        bq = qual[qoff] if qual is not None else -1
        frac = qoff / (alen - 1) if alen > 1 else 0.5
        edist = min(qoff, alen - 1 - qoff)
        if b == ALT:
            n_alt += 1
            alt_frac.append(round(frac, 3))
            alt_bq.append(int(bq))
            tlen_counter[abs(read.template_length)] += 1
        elif b == REF:
            n_ref += 1
            ref_end.append(edist)
            ref_frac.append(round(frac, 3))
        else:
            n_other += 1
    res = {"alt_incl_dups": n_alt, "ref": n_ref, "other_base": n_other, "indel_or_missing": n_gap}
    if ref_end:
        s = sorted(ref_end)
        L = len(s)
        res["ref_end_dist"] = {
            "n": L, "median": statistics.median(s), "mean": round(statistics.mean(s), 1),
            "min": s[0], "max": s[-1],
            "frac_within_5bp": round(sum(1 for d in s if d <= 5) / L, 3),
            "frac_within_30bp": round(sum(1 for d in s if d <= 30) / L, 3),
            "list": s,
        }
    if ref_frac:
        res["ref_frac_in_read_sorted"] = ref_frac
    if alt_frac:
        res["alt_frac_in_read_sorted"] = alt_frac
    if alt_bq:
        res["alt_baseq_incl_dups"] = sorted(alt_bq)
        res["alt_distinct_tlen"] = {str(k): v for k, v in sorted(tlen_counter.items())}
        res["alt_distinct_tlen_n"] = len(tlen_counter)
    return res


def context(handle, label):
    counts = {d: Counter() for d in range(-4, 5)}
    for read in handle.fetch(CHROM, P0 - 6, P0 + 7):
        if read.is_unmapped or read.is_secondary or read.is_supplementary:
            continue
        full = read.get_reference_positions(full_length=True)
        qual = read.query_qualities
        for d in range(-4, 5):
            rpos = P0 + d
            if rpos not in full:
                continue
            qoff = full.index(rpos)
            if qual is None or qual[qoff] < 20:
                continue
            counts[d][read.query_sequence[qoff]] += 1
    return {str(POS + d): dict(counts[d]) for d in sorted(counts)}


def main():
    t = bam_access.open_tumor()
    nn = bam_access.open_normal()
    derived = {}
    dt = describe(t, "TUMOR")
    dn = describe(nn, "NORMAL")
    derived["tumor_extra"] = dt
    derived["normal_extra"] = dn
    derived["neighbor_context_tumor_bqGE20"] = context(t, "TUMOR")
    derived["neighbor_context_normal_bqGE20"] = context(nn, "NORMAL")

    # alt end-position clustering vs ref baseline (reads within outer quarter of read)
    if fisher_exact and dt.get("alt_frac_in_read_sorted") and dt.get("ref_frac_in_read_sorted"):
        a = sum(1 for x in dt["alt_frac_in_read_sorted"] if x <= 0.25 or x >= 0.75)
        na = len(dt["alt_frac_in_read_sorted"])
        b_ = sum(1 for x in dt["ref_frac_in_read_sorted"] if x <= 0.25 or x >= 0.75)
        nb = len(dt["ref_frac_in_read_sorted"])
        p = fisher_exact([[a, na - a], [b_, nb - b_]])[1]
        derived["near_read_end_quarter"] = {"alt": f"{a}/{na}", "ref": f"{b_}/{nb}", "fisher_p": round(p, 4)}

    with open(EVIDENCE) as f:
        ev = json.load(f)
    ev["derived"] = derived
    ev["derived_extractor_changes"] = (
        "Modified copy (VAR0043_extractor.py) added: ref-read end-distance baseline, "
        "variant position-as-fraction within ref/alt reads, alt TLEN diversity, and "
        "BQ>=20 neighbor context at pos-4..pos+4 for both samples. Duplicates included "
        "in this view to test duplicate-dependence."
    )
    with open(EVIDENCE, "w") as f:
        json.dump(ev, f, indent=2)
    print("derived features merged into", EVIDENCE)


if __name__ == "__main__":
    main()