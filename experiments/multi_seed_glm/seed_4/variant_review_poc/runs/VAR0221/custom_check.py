import sys
scriptdir = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts"
sys.path.insert(0, scriptdir)
from bam_access import open_tumor, open_normal

chrom, pos = "chr2", 169936373  # 1-based


def md_stats(label):
    fh = open_tumor() if label == "tumor" else open_normal()
    tid = [fh.get_reference_name(i) for i in range(fh.nreferences)].index(chrom)
    ref_reads, alt_reads, other = [], [], 0
    for read in fh.fetch(chrom, pos - 1, pos):
        if read.is_unmapped or read.is_secondary or read.is_supplementary:
            continue
        pairs = read.get_aligned_pairs(with_seq=False)
        qoff = next((q for q, r in pairs if r == pos - 1), None)
        if qoff is None:
            continue  # del/skip at site
        base = read.query_sequence[qoff]
        entry = {
            "bq": read.query_qualities[qoff],
            "nm": read.get_tag("NM") if read.has_tag("NM") else None,
            "md": read.get_tag("MD") if read.has_tag("MD") else None,
            "strand": "-" if read.is_reverse else "+",
            "start": read.reference_start,
            "dup": read.is_duplicate,
        }
        if base == "G":
            alt_reads.append(entry)
        elif base == "T":
            ref_reads.append(entry)
        else:
            other += 1
    print(f"== {label} == alt n={len(alt_reads)} ref n={len(ref_reads)} other={other}")
    nm_ref = [e["nm"] for e in ref_reads if e["nm"] is not None]
    if nm_ref:
        print("ref NM dist:", {v: nm_ref.count(v) for v in sorted(set(nm_ref))})
        print("ref mean NM:", round(sum(nm_ref) / len(nm_ref), 3))
    from collections import Counter
    md_alts = Counter()
    for e in alt_reads:
        print(f"  alt: bq={e['bq']} nm={e['nm']} md={e['md']} strand={e['strand']} "
              f"start={e['start']} dup={e['dup']}")
        md_alts[e["md"]] += 1
    print("alt MD motifs:", dict(md_alts))
    fh.close()


md_stats("tumor")
print()
md_stats("normal")