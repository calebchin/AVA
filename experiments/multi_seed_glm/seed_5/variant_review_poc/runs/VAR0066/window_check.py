"""Custom window check for VAR0066 (scratch; reads BAMs via shared bam_access helper only).

Diff from shared extract_pileup_features.py: pileups a +/-20bp window around chr9:5817180
instead of a single column; per-position base counts, per-position non-ref counts split by
base-quality (>=20 vs <20), and pysam pileup-column indel flag counts, to check whether the
candidate G>A could be miscalled from a nearby indel or low-quality region.
"""
import json, sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

CHROM, POS = "chr9", 5817180
WIN = 20
p0 = POS - 1
out = {}

for tag, openf in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = openf()
    per_pos = {}
    for col in bam.pileup(CHROM, p0 - WIN, p0 + WIN + 1, truncate=False, stepper="nofilter",
                          max_depth=100000, min_base_quality=0, ignore_overlaps=False):
        rp = col.reference_pos + 1
        if rp < POS - WIN or rp > POS + WIN:
            continue
        bases = collections.Counter()
        loq_nonref = 0
        indel_reads = 0
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_duplicate or aln.is_secondary or aln.is_supplementary:
                continue
            if pr.indel:
                indel_reads += 1
            if pr.is_del:
                bases["*"] += 1
                continue
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            b = aln.query_sequence[qpos].upper()
            bq = int(aln.query_qualities[qpos]) if aln.query_qualities is not None else 0
            bases[b] += 1
            if b != "G" and bq < 20:
                loq_nonref += 1
        per_pos[rp] = dict(counts=dict(bases), nonref_BQ_lt20=loq_nonref, indel_reads=indel_reads)
    out[tag] = per_pos
    bam.close()

for tag in ("tumor", "normal"):
    print(f"== {tag} ==")
    for rp in sorted(out[tag]):
        c = out[tag][rp]["counts"]
        tot = sum(c.values())
        nonG = tot - c.get("G", 0)
        line = (f"{rp}: tot={tot} " + " ".join(f"{b}:{n}" for b, n in sorted(c.items())) +
                f" | nonRef BQ<20={out[tag][rp]['nonref_BQ_lt20']} indel_reads={out[tag][rp]['indel_reads']}")
        if rp == POS:
            line += "   <-- CANDIDATE"
        print(" " + line)

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0066/window_check.json", "w") as fh:
    json.dump(out, fh, indent=2)