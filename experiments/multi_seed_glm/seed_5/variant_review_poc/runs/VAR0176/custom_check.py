import sys, os, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access
import collections

CHROM, POS0, REF, ALT = "chr4", 3410974 - 1, "C", "T"

for name, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    nm_by_base = collections.defaultdict(list)
    bases = collections.Counter()
    bq_by_base = collections.defaultdict(list)
    end_dist_by_base = collections.defaultdict(list)
    start_by_base = collections.defaultdict(list)
    alt_qnames = []
    flank_alts = collections.Counter()
    for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                bases["<none>"] += 1
                continue
            b = aln.query_sequence[qpos].upper()
            bases[b] += 1
            try:
                nm = int(aln.get_tag("NM"))
            except KeyError:
                nm = -1
            nm_by_base[b].append(nm)
            if aln.query_qualities is not None:
                bq_by_base[b].append(int(aln.query_qualities[qpos]))
            qlen = aln.query_length or len(aln.query_sequence)
            end_dist_by_base[b].append(min(qpos, qlen - 1 - qpos))
            start_by_base[b].append(aln.reference_start)
            if b == ALT:
                alt_qnames.append((aln.qname, aln.is_reverse, aln.mapping_quality, aln.reference_start))
    print(f"=== {name} ===")
    print("base counts:", dict(bases))
    for b in sorted(nm_by_base):
        v = nm_by_base[b]
        print(f"  NM[{b}]: n={len(v)} dist={dict(sorted(collections.Counter(v).items()))}")
    print("  alt fragment starts:", sorted(set(start_by_base[ALT])))
    print("  ref fragment starts:", sorted(set(start_by_base[REF])))
    # mate overlap check among alt reads: same qname appearing twice
    qc = collections.Counter(q for q, *_ in alt_qnames)
    print("  alt qnames:", alt_qnames)
    print("  qname multiplicity >1:", {q: c for q, c in qc.items() if c > 1})
    # flanking context: +/- window alt occurrences (homopolymer / neighbor error check)
    for wch in (POS0 - 1, POS0 + 1):
        cnt = collections.Counter()
        for col in bam.pileup(CHROM, wch, wch + 1, truncate=True, stepper="nofilter",
                              max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
            if col.reference_pos != wch:
                continue
            for pr in col.pileups:
                aln = pr.alignment
                qp = pr.query_position
                if qp is not None and aln.query_sequence is not None:
                    cnt[aln.query_sequence[qp].upper()] += 1
        print(f"  flank pos {wch + 1}: {dict(cnt)}")
    bam.close()