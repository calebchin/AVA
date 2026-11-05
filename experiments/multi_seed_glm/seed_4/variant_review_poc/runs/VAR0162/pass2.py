"""VAR0162 second pass: test local-misalignment / read-cluster hypothesis.
 - full mismatch table with read positions for every read overlapping locus
 - local consensus sequence 83388860-83388900
 - read length & alignment-CIGAR context
 - strand breakdown of reads carrying the 83388877 G>T allele
 - which tumor reads carry >1 non-ref base in the 83388870-80 block
"""
import sys, collections, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal  # noqa: E402

CHROM, POS = "chr8", 83388879
POS0 = POS - 1


def run(f, label):
    reads = [r for r in f.fetch(CHROM, POS0 - 40, POS0 + 40)
             if not (r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate)]
    # consensus over block
    lo, hi = POS0 - 25, POS0 + 25
    cnt = collections.defaultdict(collections.Counter)
    for r in reads:
        refpos = r.get_reference_positions()
        seq, qual = r.query_sequence, r.query_qualities
        for i, p in enumerate(refpos):
            if lo <= p <= hi:
                cnt[p][seq[i]] += 1
    cons = {p: c.most_common(1)[0][0] for p, c in cnt.items()}
    seqblock = "".join(cons.get(p, "?") for p in range(lo, hi + 1))
    print(f"[{label}] block {lo+1}-{hi}: {seqblock}")
    print(f"[{label}]   site marker at offset {POS0-lo}: cons base = {cons.get(POS0)}")

    per_read = []
    for r in reads:
        refpos = r.get_reference_positions()
        seq, qual = r.query_sequence, r.query_qualities
        rp2i = {p: i for i, p in enumerate(refpos)}
        cov_site = POS0 in rp2i
        if not cov_site:
            continue
        i = rp2i[POS0]
        base, bq = seq[i], int(qual[i])
        mism = [(p + 1, seq[j], int(qual[j]))
                for j, p in enumerate(refpos) if lo <= p <= hi and cons.get(p) and seq[j] != cons[p]]
        per_read.append({
            "base": base, "bq": bq,
            "strand": "-" if r.is_reverse else "+",
            "mapq": r.mapping_quality,
            "read_len_query": r.query_length,
            "alen": r.query_alignment_length,
            "start": r.reference_start + 1,
            "cigar": r.cigarstring[:40],
            "nm": r.get_tag("NM") if r.has_tag("NM") else None,
            "tlen": r.template_length if r.is_paired else None,
            "mate_start": r.next_reference_start + 1 if (r.is_paired and r.next_reference_start >= 0) else None,
            "block_mism": mism,
            "qname": r.query_name[:10],
        })
    per_read.sort(key=lambda d: d["start"])
    altb = [d for d in per_read if d["base"] == "T"]
    refb = [d for d in per_read if d["base"] == "C"]
    print(f"[{label}] site base counts: T={len(altb)} C={len(refb)} other={len(per_read)-len(altb)-len(refb)}")
    print(f"[{label}] ref BQ at site: " + " ".join(str(d["bq"]) for d in refb))
    print(f"[{label}] ref query lengths: " + " ".join(str(d["read_len_query"]) for d in refb))
    print(f"[{label}] ALT-reads detail:")
    for d in altb:
        print("   ", d["qname"], "strand", d["strand"], "mapq", d["mapq"], "bq_site", d["bq_site"] if "bq_site" in d else d["bq"],
              "qlen", d["read_len_query"], "alen", d["alen"], "start", d["start"], "tlen", d["tlen"],
              "mate", d["mate_start"], "cigar", d["cigar"], "nm", d["nm"], "block_mism", d["block_mism"])
    # strand of alt and of the 83388877 T allele
    f77 = [d for d in per_read if any(m[0] == 83388877 and m[1] == "T" for m in d["block_mism"])]
    print(f"[{label}] reads with T at 83388877 (incl. site-alt): n={len(f77)}",
          collections.Counter(d["strand"] for d in f77),
          "bqs", sorted(m[2] for d in f77 for m in d["block_mism"] if m[0] == 83388877))
    # reads with >=2 mismatches in block (misalignment signature)
    multi = [d for d in per_read if len(d["block_mism"]) >= 2]
    print(f"[{label}] reads with >=2 block mismatches: n={len(multi)}",
          collections.Counter(d["base"] for d in multi))
    for d in multi[:8]:
        print("     ", d["qname"], d["base"], d["strand"], "bq", d["bq"], "mapq", d["mapq"], "qlen", d["read_len_query"], d["block_mism"])
    # block mismatch allele type histogram
    ty = collections.Counter()
    for d in per_read:
        for m in d["block_mism"]:
            ty[f"{m[1]}"] += 1
    print(f"[{label}] block mismatch observed-base histogram:", ty)


t, n = open_tumor(), open_normal()
run(t, "TUMOR")
run(n, "NORMAL")