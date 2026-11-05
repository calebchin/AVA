"""Same as doublet_check but keyed by query_name (stable across columns) so the
4-position haplotype pattern per read is exact. Also records BQ per position."""
import json, sys, time
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

positions = [67282064, 67282065, 67282069, 67282070, 67282074, 67282075, 67282080]
POS0_SET = {p - 1 for p in positions}
lo, hi = min(POS0_SET), max(POS0_SET)

def once(bam):
    by_read = {}
    for col in bam.pileup("chr5", lo, hi + 1, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        rp = col.reference_pos
        if rp not in POS0_SET:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                continue
            qp = pr.query_position
            if qp is None or aln.query_sequence is None:
                continue
            bq = int(aln.query_qualities[qp]) if aln.query_qualities is not None else None
            d = by_read.setdefault(aln.query_name, {"start": int(aln.reference_start),
                                                    "strand": "-" if aln.is_reverse else "+"})
            d["p%d" % (rp + 1)] = [aln.query_sequence[qp].upper(), bq]
    return by_read

out = {}
for opener, tag in ((bam_access.open_tumor, "tumor"), (bam_access.open_normal, "normal")):
    by_read, last = None, None
    for attempt in range(6):
        bam = opener()
        try:
            by_read = once(bam); break
        except Exception as e:
            last = e; by_read = None
        finally:
            try: bam.close()
            except Exception: pass
        time.sleep(4)
    if by_read is None:
        raise SystemExit(f"{tag} failed: {last}")
    counts = {p: {} for p in positions}
    reads_at_64 = [d for d in by_read.values() if d.get("p67282064")]
    pat = {}
    for name, d in by_read.items():
        base64 = d.get("p67282064", [None])[0]
        if base64 is None: continue
        for p in positions:
            b = d.get("p%d" % p, [None])[0]
            if b is not None:
                counts[p][b] = counts[p].get(b, 0) + 1
        key = tuple(d.get("p%d" % p, [None])[0] for p in positions)
        pat[str(key)] = pat.get(str(key), 0) + 1
        if base64 == "T":
            out.setdefault("variant_reads_detail", []).append({"sample": tag, "name": name, **d})
    out[tag] = {"counts": counts, "patterns": pat, "n_reads_at_locus": len(reads_at_64)}

path = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0252/doublet_check2.json"
with open(path, "w") as fh: json.dump(out, fh, indent=2)
print(json.dumps(out, indent=2))
