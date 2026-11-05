#!/usr/bin/env python
"""Probe 3: pileup alt composition at neighboring positions (67282064/65/69/70/74/75/80/104)
and a 1kb-window scan for forward-strand-only alt clusters in tumor vs normal."""
import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

WINDOW = (67281500, 67282600)

def scan(label, opener, focus_positions):
    bam = opener()
    print(f"== {label} ==")
    # focused pileup at neighbor positions
    for p in focus_positions:
        cnt = collections.Counter()
        reads_info = []
        for col in bam.pileup("chr5", p - 1, p, truncate=True, stepper="nofilter",
                              max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
            if col.reference_pos != p - 1:
                continue
            for pr in col.pileups:
                aln = pr.alignment
                if aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
                    continue
                if pr.query_position is None or aln.query_sequence is None:
                    continue
                b = aln.query_sequence[pr.query_position].upper()
                bq = int(aln.query_qualities[pr.query_position]) if aln.query_qualities else None
                cnt[b] += 1
                if b not in ("C",):
                    reads_info.append(f"{b}/mq{aln.mapping_quality}/{'R' if aln.is_reverse else 'F'}/bq{bq}/{aln.query_name[-14:]}")
            break
        print(f"  pos {p}: {dict(cnt)} nonC-reads: {reads_info}")
    # window scan
    pos_alts = collections.defaultdict(list)
    for col in bam.pileup("chr5", WINDOW[0], WINDOW[1], stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        p0 = col.reference_pos
        fwd = rev = 0
        nonref = []
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
                continue
            if pr.query_position is None or aln.query_sequence is None or aln.query_qualities is None:
                continue
            b = aln.query_sequence[pr.query_position].upper()
            bq = int(aln.query_qualities[pr.query_position])
            if bq < 20:
                continue
            nonref.append((b, aln.is_reverse, aln.query_name))
        if nonref:
            counts = collections.Counter(b for b, _, _ in nonref)
            reads_fwd = [t for t in nonref if not t[1]]
            reads_rev = [t for t in nonref if t[1]]
            print(f"  win pos {p0+1}: cov={sum(1 for pr in col.pileups if not (pr.alignment.is_duplicate or pr.alignment.is_secondary or pr.alignment.is_supplementary or pr.alignment.is_qcfail) and pr.query_position is not None)} nonref={dict(counts)} fwd={len(reads_fwd)} rev={len(reads_rev)}")
    bam.close()

if __name__ == "__main__":
    focus = [67282064, 67282065, 67282069, 67282070, 67282074, 67282075, 67282080, 67282104]
    scan("TUMOR", bam_access.open_tumor, focus)
    scan("NORMAL", bam_access.open_normal, focus)