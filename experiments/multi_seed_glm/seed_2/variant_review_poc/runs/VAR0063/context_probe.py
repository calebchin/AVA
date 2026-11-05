"""CIGAR-aware context probe: for each primary read overlapping chr11:1873867,
build the read's sequence across the reference window 1873857..1873877 (1-based),
marking ref-mismatched (lowercase) and skipped/deleted (.) positions.
Read-only. Variant-position base and CIGAR are also recorded.
"""
import sys, json, time
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CHROM = "chr11"
REFLO, REFHI = 1873856, 1873877          # 0-based exclusive window [REFLO, REFHI)
VAR0 = 1873866                            # 0-based variant pos
REF, ALT = "A", "G"
WLO, WHI = 1873857, 1873878


def window_refseq(aln):
    """Reference-coordinate string for window; ref bases, alt-read mismatch shown as-is."""
    pairs = aln.get_aligned_pairs(matches_only=False)
    qseq = aln.query_sequence or ""
    out = []
    var_base = None
    var_bq = None
    for q, r in pairs:
        if r is None:
            continue
        if r < WLO or r >= WHI:
            continue
        if q is None:
            out.append(".")           # deletion/skip at this read position
            if r == VAR0:
                var_base = "."
            continue
        refb = REF if r == VAR0 else None   # A assumed ref; we don't have a reference fasta
        base = qseq[q].upper()
        if r == VAR0:
            var_base = base
            if aln.query_qualities is not None:
                var_bq = int(aln.query_qualities[q])
        out.append(base)
    return "".join(out), var_base, var_bq


def probe(bam, label, tries=6):
    last = None
    for attempt in range(tries):
        try:
            return _once(bam, label)
        except Exception as e:
            last = e
            print(f"[retry] {label} attempt {attempt+1}: {e}")
            time.sleep(3)
    raise RuntimeError(last)


def _once(bam, label):
    rows = []
    for aln in bam.fetch(CHROM, REFLO, REFHI):
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
            continue
        seq, vb, vbq = window_refseq(aln)
        if not seq:
            continue
        rows.append(dict(start_1b=int(aln.reference_start) + 1, rev=bool(aln.is_reverse),
                         mapq=int(aln.mapping_quality), cigar=aln.cigarstring,
                         var_base=vb, var_bq=vbq, win=seq, qname_last=aln.query_name[-6:]))
    return rows


def main():
    report = {}
    for label, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
        rows = probe(opener(), label)
        rows.sort(key=lambda r: (r["start_1b"], r["rev"]))
        report[label] = rows
        alts = [r for r in rows if r["var_base"] == ALT]
        refs = [r for r in rows if r["var_base"] == REF]
        print(f"== {label}: n={len(rows)} ref={len(refs)} alt={len(alts)} "
              f"other={len(rows)-len(alts)-len(refs)}")
        withdel = [r for r in rows if "." in r["win"]]
        print(f"   reads with deletion/skip inside window: {len(withdel)}")
        for r in rows:
            print(f'   {r["start_1b"]} {"R" if r["rev"] else "F"} MQ{r["mapq"]} '
                  f'cig={r["cigar"]} var={r["var_base"]}/{r["var_bq"]} '
                  f'del={("." in r["win"])} {r["win"]}')
    with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/"
              "variant_review_poc/runs/VAR0063/context_probe.json", "w") as f:
        json.dump(report, f, indent=2)


if __name__ == "__main__":
    main()