"""probe7 (VAR0098): FRAGMENT-level adjudication evidence.
- consensus base per 0-based position from tumor+normal REF reads with MQ>=40 and BQ>=30.
- reads fetched at locus, paired by query_name into fragments; per fragment report both
  mates' start/mapq/rev/base-at-locus/cigar/NM, union of mismatches vs consensus
  (offset relative to locus, alt base, BQ, consensus base), and mate chrom/mate start.
- classification: fragments whose reads show ONLY the variant mismatch (clean) vs
  fragments with any extra mismatch (divergent-source class).
"""
import sys, os, json, collections
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr3", 127619598, "G", "A"
POS0 = POS - 1


def full_base_map(read):
    d = {}
    ref = read.reference_start
    q = 0
    for (op, ln) in read.cigartuples or ():
        if op in (0, 7, 8):
            for k in range(ln):
                d[ref + k] = (read.query_sequence[q + k], read.query_qualities[q + k])
            ref += ln; q += ln
        elif op in (1, 4):
            q += ln
        elif op in (2, 3):
            ref += ln
        else:
            q += ln; ref += ln
    return d


def gather(opener):
    bf = opener()
    frags = {}
    for r in bf.fetch(CHROM, POS0 - 3, POS0 + 4):
        if r.is_secondary or r.is_supplementary or r.is_duplicate or r.is_unmapped or r.is_qcfail:
            continue
        m = full_base_map(r)
        if POS0 not in m:
            continue
        key = (r.query_name, r.reference_start)
        frags.setdefault(r.query_name, []).append(dict(
            start=r.reference_start, mapq=r.mapping_quality, rev=r.is_reverse,
            base=m[POS0][0], bq=m[POS0][1], nm=r.get_tag("NM") if r.has_tag("NM") else None,
            cigar=r.cigarstring, m=m,
            mate_chrom=None if r.next_reference_id < 0 else r.get_reference_name() if False else None,
            mate_tid=r.next_reference_id, mate_start=r.next_reference_start,
            proper=r.is_proper_pair,
            name=r.query_name))
    bf.close()
    return frags


def main():
    tum = gather(open_tumor)
    nor = gather(open_normal)
    # consensus from ref-allele fragments, both samples, MQ>=40, BQ>=30
    cons = collections.defaultdict(collections.Counter)
    for frags in (tum, nor):
        for name, rs in frags.items():
            for r in rs:
                if r["base"] == REF and r["mapq"] >= 40:
                    for p, (b, q) in r["m"].items():
                        if q >= 30:
                            cons[p][b] += 1
    RB = {p: (c.most_common(1)[0][0] if c else None) for p, c in cons.items()}
    summary = {}
    for lab, frags in (("tumor", tum), ("normal", nor)):
        rows = []
        for name, rs in sorted(frags.items(), key=lambda kv: min(r["start"] for r in kv[1])):
            base = rs[0]["base"]
            is_frag_alt = any(r["base"] == ALT for r in rs)
            mms = []
            for r in rs:
                for p, (b, q) in sorted(r["m"].items()):
                    if RB.get(p) and b != RB[p] and q >= 20:
                        mms.append([p - POS0, b, q, RB[p]])
            frag_mm = sorted({tuple(x) for x in mms})
            rows.append({"name": name[:24], "n_reads": len(rs),
                         "locus_alleles": sorted(set(r["base"] for r in rs)),
                         "mates": [[r["start"], r["mapq"], r["rev"], r["bq"], r["nm"], r["cigar"],
                                    r["mate_tid"], r["proper"]] for r in rs],
                         "extra_mismatches": [list(x) for x in frag_mm if x[0] != 0],
                         "variant_mismatch_seen": any(x[0] == 0 for x in frag_mm)})
            summary.setdefault(lab, []).append(rows[-1])
        print(f"### {lab}: {len(rows)} fragments")
        for row in rows:
            tag = "ALT" if "A" in row["locus_alleles"] else "ref"
            extra = row["extra_mismatches"]
            print(f" {tag} frag {row['name']} starts={row['mates']} extraMM={extra}")
    # fragment-level counts
    ta = [r for r in summary["tumor"] if "A" in r["locus_alleles"]]
    print("\nTUMOR ALT fragments:", len(ta))
    cleanc = 0
    for r in ta:
        has_extra = bool(r["extra_mismatches"])
        if not has_extra:
            cleanc += 1
            print(f"  {r['name']} starts={[m[0] for m in r['mates']]} mq={[m[1] for m in r['mates']]} nm={[m[4] for m in r['mates']]}")
    print("  clean (variant-only) fragments:", cleanc)
    here = os.path.dirname(os.path.abspath(__file__))
    with open(os.path.join(here, "fragment_evidence.json"), "w") as f:
        json.dump(summary, f, indent=1)


if __name__ == "__main__":
    main()