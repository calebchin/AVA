"""Supplementary read-level checks for VAR0144 chr8:112776482 G>C (custom, derived from bam_access)."""
import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
import bam_access

CHROM, POS = "chr8", 112776482
POS0 = POS - 1

bt = bam_access.open_tumor()
bn = bam_access.open_normal()
pos1 = bt.tell()  # unused
for bam in (bt, bn):
    for r in bam.fetch(CHROM, POS0 - 100, POS0 + 101):
        pass

ref_reads_nm = collections.Counter()
alt_reads = collections.Counter()
second_mism = []
mate_start_spread = set()
for bam, name in ((bt, "tumor"), (bn, "normal")):
    ref_nm = collections.Counter()
    for r in bam.fetch(CHROM, POS0 - 120, POS0 + 121):
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        seq = r.query_sequence
        if seq is None:
            continue
        # find query base at reference position POS0
        qpos = r.get_reference_positions(full_length=False)
        idx = None
        for i, rp in enumerate(qpos):
            if rp == POS0:
                idx = i
                break
        nm = r.get_tag("NM") if r.has_tag("NM") else None
        if idx is None:
            continue
        base = seq[idx].upper()
        bq = r.query_qualities[idx] if r.query_qualities else None
        if base == "C":
            alt_reads[name] += 1
            # locate all mismatched query positions for this read
            mism = []
            for i, rp in enumerate(qpos):
                if rp is None:
                    continue
                b = seq[i].upper()
                if b != "":
                    mism.append(rp)
            second_mism.append((name, r.query_name, nm, [rp - POS0 for rp in mism if rp != POS0], r.reference_start, r.next_reference_start))
        elif base == "G":
            ref_nm[nm] += 1
    if name == "tumor":
        ref_reads_nm = ref_nm
    print(name, "ref NM distribution:", dict(sorted(ref_nm.items())))

# mate-fragment distinctness among tumor alt reads
tstart = set()
other_mism_positions = collections.Counter()
for name, qn, nm, offs, refstart, nextstart in second_mism:
    if name == "tumor":
        tstart.add((refstart, nextstart))
    for o in offs:
        other_mism_positions[(name, o)] += 1

print("tumor alt distinct (read_start,mate_start) pairs:", len(tstart), "of", sum(v for k, v in alt_reads.items() if k == "tumor"))
print("non-variant mismatch offsets relative to VAR0144 (tumor+normal alt reads):", dict(other_mism_positions))
print("normal alt count:", alt_reads["normal"])