import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr3", 168836999, "A", "T"
WINDOW = 30


def probe(tag, fh):
    print(f"--- {tag} ---")
    for r in fh.fetch(CHROM, POS - 1, POS):
        if r.is_unmapped or r.is_secondary or r.is_supplementary:
            continue
        # find the base at our position (0-based offset POS-1)
        seq = r.query_sequence
        if seq is None:
            continue
        try:
            qpos = r.get_reference_positions().index(POS - 1)
        except ValueError:
            continue
        base = seq[qpos]
        end_dist = min(qpos, len(seq) - 1 - qpos)
        if base == ALT:
            # full read detail: ref base at this read, all mismatches within +-30bp window
            rp = r.get_reference_positions()
            lo = max(0, POS - 1 - WINDOW - (rp[qpos] - (POS - 1) - WINDOW))
            mism = []
            for p, b in zip(rp, seq):
                if abs(p - (POS - 1)) <= WINDOW:
                    # reference base unknown; just count non-ref-by-pileup? We can't
                    # access the reference; instead report positions where the read
                    # base equals neither the pileup-consensus at that position.
                    mism.append((p + 1, b))
            md = r.get_forward_qualities()
            print(f"ALT read name={r.query_name} sample={tag} strand={'+' if not r.is_reverse else '-'} "
                  f"mapq={r.mapping_quality} bq_at_site={md[qpos]} end_dist={end_dist} "
                  f"read_len={len(seq)} start={r.reference_start + 1} nm={r.get_tag('NM') if r.has_tag('NM') else '?'} "
                  f"mate_start={r.next_reference_start}")
            # consensus-based mismatch scan in window for THIS read
            pile = {}
            for r2 in fh.fetch(CHROM, POS - WINDOW, POS + WINDOW):
                if r2.is_unmapped or r2.is_secondary or r2.is_supplementary:
                    continue
                s2 = r2.query_sequence
                for p, b in zip(r2.get_reference_positions(), s2):
                    if abs(p - (POS - 1)) <= WINDOW:
                        pile.setdefault(p, []).append(b)
            bad = []
            for a, b in mism:
                counts = pile.get(a - 1, [])
                cons = max(set(counts), key=counts.count) if counts else None
                frac = counts.count(cons) / len(counts) if counts else 0
                if b != cons and frac >= 0.8:
                    bad.append((a, b, f"{frac:.2f}"))
            print(f"  mismatches vs local consensus (window +-{WINDOW}bp): {len(bad)}")
            for x in bad[:12]:
                print(f"    pos={x[0]} read_base={x[1]} consensus_frac={x[2]}")
    return len([r for r in fh.fetch(CHROM, POS - 1, POS)
                if not (r.is_unmapped or r.is_secondary or r.is_supplementary)])


probe("TUMOR", open_tumor())
probe("NORMAL", open_normal())