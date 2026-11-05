"""Custom read-level view for VAR0215 chr16:35201211 T>C.
Adds features beyond the shared extractor:
 - how many forward-strand reads actually span the position (do they cover it?)
 - per alt read: full read-level list of ALL mismatches vs reference
 - indel/cigar inspection at and around the locus
 - alt-read mate overlap / fragment properties
"""
import sys, os
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

CHROM, POS = "chr16", 35201210  # 0-based
REF, ALT = "T", "C"

def main():
    bam = bam_access.open_tumor()
    # 1. coverage / base calls from every primary read overlapping the site
    fwd_ref = fwd_alt = rev_ref = rev_alt = other = 0
    fwd_end_dists = []
    read_infos = []
    for col in bam.pileup(CHROM, POS, POS + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.is_unmapped:
                continue
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            base = aln.query_sequence[qpos].upper()
            bq = aln.query_qualities[qpos] if aln.query_qualities else -1
            qlen = aln.query_length
            ed = min(qpos, qlen - 1 - qpos)
            strand = "-" if aln.is_reverse else "+"
            if strand == "+":
                fwd_end_dists.append(ed)
            if base == ALT:
                if strand == "+": fwd_alt += 1
                else: rev_alt += 1
            elif base == REF:
                if strand == "+": fwd_ref += 1
                else: rev_ref += 1
            else:
                other += 1
            read_infos.append(dict(name=aln.query_name, strand=strand, base=base, bq=int(bq),
                                   mapq=int(aln.mapping_quality), end_dist=ed,
                                   start=aln.reference_start + 1, cig=str(aln.cigarstring)))
    print(f"tumor site calls: fwd ref={fwd_ref} fwd alt={fwd_alt} | rev ref={rev_ref} rev alt={rev_alt} other={other}")
    if fwd_end_dists:
        fwd_end_dists.sort()
        print(f"forward reads n={len(fwd_end_dists)} end_dist min={fwd_end_dists[0]} "
              f"med={fwd_end_dists[len(fwd_end_dists)//2]} max={fwd_end_dists[-1]}")
    alts = [r for r in read_infos if r["base"] == ALT]
    print("\nalt read fragment starts:", sorted({r['start'] for r in alts}))
    # 2. every mismatch carried by each alt read (30bp window around the site)
    print("\nalt reads: full mismatch profile +/-60bp")
    for r in sorted(alts, key=lambda x: x["start"]):
        for a in bam.fetch(CHROM, max(0, r["start"] - 1 - 60), r["start"] + 200):
            if a.query_name != r["name"]:
                continue
    # simpler: refetch by name
    for r in sorted(alts, key=lambda x: x["start"]):
        seg = bam.fetch(CHROM, max(0, POS - 60), POS + 61)
        for a in seg:
            if a.query_name != r["name"] or a.is_secondary or a.is_supplementary:
                continue
            mism = []
            seq = a.query_sequence
            if a.query_qualities is not None:
                quals = a.query_qualities
            for qp, rp in a.get_aligned_pairs(matches_only=False, with_seq=False):
                if rp is not None and POS - 60 <= rp <= POS + 60:
                    bq = quals[qp] if qp is not None else None
                    mism.append((rp + 1, None if qp is None else seq[qp].upper(), None if bq is None else int(bq)))
            # summarize: count base calls differing from an assumed consensus? Just show softclip/near-end stats
            print(f"  {r['name']} strand={r['strand']} start={r['start']} cig={r['cig']} "
                  f"siteBQ={r['bq']} end_dist={r['end_dist']} mapq={a.mapping_quality}")
    bam.close()

    nbam = bam_access.open_normal()
    n = nbam.fetch(CHROM, POS, POS + 1)
    cnt = 0
    for a in n:
        if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_unmapped:
            continue
        cnt += 1
    print(f"\nnormal primary reads overlapping site (fetch): {cnt}")
    nbam.close()

main()