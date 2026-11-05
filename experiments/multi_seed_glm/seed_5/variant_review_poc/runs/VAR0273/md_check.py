"""Resolve MD vs query base orientation for VAR0273 alt reads (empirical check)."""
import sys
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

CHROM = "chr22"; POS0 = 23237703 - 1

def parse_md(md):
    import re
    subs = []
    i, rp = 0, 0
    while i < len(md):
        c = md[i]
        if c.isdigit():
            j = i
            while j < len(md) and md[j].isdigit(): j += 1
            rp += int(md[i:j]); i = j
        elif c == "^":
            j = i + 1
            while j < len(md) and md[j].isalpha(): j += 1
            rp += (j - i - 1); i = j
        elif c.isalpha():
            subs.append((rp, c)); rp += 1; i += 1
        else:
            i += 1
    return subs

def main():
    bt = bam_access.open_tumor()
    n = 0
    for col in bt.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                         max_depth=1000000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0: continue
        for pr in col.pileups:
            aln = pr.alignment; qpos = pr.query_position
            if qpos is None or aln.query_sequence is None: continue
            if aln.is_secondary or aln.is_supplementary: continue
            base = aln.query_sequence[qpos].upper()
            if base != "A": continue
            md = aln.get_tag("MD") if aln.has_tag("MD") else None
            subs = parse_md(md) if md else []
            cands = [(rp, letter) for rp, letter in subs if rp == POS0]
            for rp, letter in cands:
                # find query pos at rp
                qp = None
                for pair in aln.get_aligned_pairs():
                    if pair[0] == rp:
                        qp = pair[1]; break
                qbase = aln.query_sequence[qp].upper() if qp is not None else None
                qorig = None
                if qp is not None and aln.is_reverse:
                    # original read-strand base = complement of stored
                    qorig = {"A": "T", "C": "G", "G": "C", "T": "A"}.get(qbase)
                elif qp is not None:
                    qorig = qbase
                print(f"start={aln.reference_start} rev={aln.is_reverse} MDletter={letter} "
                      f"stored_qbase={qbase} orig_read_strand_base={qorig}")
            n += 1
            if n >= 11: break
        if n >= 11: break
    bt.close()

if __name__ == "__main__":
    main()