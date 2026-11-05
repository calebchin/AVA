"""Context check for VAR0310 (chr2:224831845 A>C).

Modified-copy extras (read-only; alignments via shared bam_access helper):
  1. NM histogram over REF reads as well as ALT reads (is NM=1 global?).
  2. +/-15bp neighboring-pileup scan (tumor+normal) for adjacent variant /
     misalignment hotspot.
Uses the shared extractor's exact pileup parameters (stepper='nofilter',
min_base_quality=0, ignore_overlaps=False).
"""
import collections
import sys

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access  # noqa: E402

CHROM, POS1 = "chr2", 224831845
POS0 = POS1 - 1
REF, ALT = "A", "C"
FLANK = 15


def scan(bam, label):
    print(f"== {label} ==", flush=True)
    nm_hist = {"alt": collections.Counter(), "ref": collections.Counter()}
    for col in bam.pileup(CHROM, POS0 - FLANK, POS0 + FLANK + 1, truncate=True,
                          stepper="nofilter", max_depth=1_000_000,
                          min_base_quality=0, ignore_overlaps=False):
        p1 = col.reference_pos + 1
        if abs(p1 - POS1) > FLANK:
            continue
        cnt = collections.Counter()
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            base = aln.query_sequence[qpos].upper()
            cnt[base] += 1
            if p1 == POS1:
                try:
                    nm = int(aln.get_tag("NM"))
                except KeyError:
                    nm = -1
                if base == ALT:
                    nm_hist["alt"][nm] += 1
                elif base == REF:
                    nm_hist["ref"][nm] += 1
        if p1 == POS1:
            print(f"  site {p1}: reads={sum(cnt.values())} counts={dict(cnt)}", flush=True)
        elif p1 >= POS1 - 5 or p1 <= POS1 + 5:
            top, topn = cnt.most_common(1)[0]
            minor = {k: v for k, v in cnt.items() if k != top}
            if minor and sum(cnt.values()) >= 5:
                print(f"  neighbor {p1}: n={sum(cnt.values())} top={top}x{topn} minor={minor}", flush=True)
    for grp in ("alt", "ref"):
        print(f"  NM[{grp}]: {dict(sorted(nm_hist[grp].items()))}", flush=True)


scan(bam_access.open_tumor(), "TUMOR")
scan(bam_access.open_normal(), "NORMAL")
print("DONE", flush=True)