import sys, json, time, os
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

OUTD = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0159"
positions = [188956624, 188956625, 188956626, 188956627, 188956629, 188956630, 188956631, 188956632]

def one_pos(bam, pos1):
    pos0 = pos1 - 1
    counts = {}
    for col in bam.pileup("chr3", pos0, pos0+1, truncate=True, stepper="nofilter", max_depth=1000000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != pos0: continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_duplicate or aln.is_secondary or aln.is_supplementary: continue
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                counts["del/skip"] = counts.get("del/skip", 0) + 1
                continue
            b = aln.query_sequence[qpos].upper()
            bq = int(aln.query_qualities[qpos]) if aln.query_qualities is not None else -1
            k = f"{b}|{'-' if aln.is_reverse else '+'}|bq<=20"
            counts[k] = counts.get(k, 0) + 1
    return counts

for tag, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    res = {}
    for p in positions:
        ok = False
        for attempt in range(8):
            try:
                bam = opener()
                res[str(p)] = one_pos(bam, p)
                bam.close()
                ok = True
                break
            except Exception as e:
                if attempt == 7:
                    res[str(p)] = {"error": str(e)[:120]}
                try:
                    bam.close()
                except Exception:
                    pass
                time.sleep(4)
        print(f"{tag} {p}: {res.get(str(p))}", flush=True)
    with open(os.path.join(OUTD, f"context_pileups_{tag}.json"), "w") as fh: json.dump(res, fh, indent=2)
