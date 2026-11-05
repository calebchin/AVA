"""VAR0242 extra context probe (custom, my workdir): pileup +/-10bp around the site
in tumor and normal, to check for local depth anomalies (breakpoint/paralog
misalignment) and neighboring mismatch clouds. Uses bam_access only."""
import sys, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CHROM, POS = "chr7", 104907465
pos0 = POS - 1
out = {}
for tag, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    per_pos = {}
    for col in bam.pileup(CHROM, pos0 - 10, pos0 + 11, truncate=False, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        p = col.reference_pos
        counts = collections.Counter()
        nms = []
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qpos = pr.query_position
            if qpos is None:
                counts["del/skip"] += 1
                continue
            if aln.query_sequence is not None:
                counts[aln.query_sequence[qpos].upper()] += 1
            try:
                nms.append(int(aln.get_tag("NM")))
            except KeyError:
                pass
        per_pos[p + 1] = dict(counts=dict(counts),
                              nm_mean=(round(sum(nms) / len(nms), 2) if nms else None))
    close_quiet = True
    try:
        bam.close()
    except Exception:
        pass
    out[tag] = per_pos

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0242/context_probe.json", "w") as fh:
    json.dump(out, fh, indent=2)

for tag in ("tumor", "normal"):
    print(f"# {tag} (+/-10bp of chr7:104907465)")
    for p in range(POS - 10, POS + 11):
        d = out[tag].get(str(p)) or out[tag].get(p)
        if d is None:
            print(f"  {p}: no column")
            continue
        star = " <-site" if p == POS else ""
        print(f"  {p}: depth={sum(d['counts'].values())} {d['counts']} nm_mean={d['nm_mean']}{star}")