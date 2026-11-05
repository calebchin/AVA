"""Pileup of the tumor+normal at the candidate locus and adjacent C positions
(67282065, 67282069, 67282070) to see whether the alt reads' extra T bases
are confined to the same 4 supporting reads (one coherent haplotype) and what
the ref reads call there."""
import json, re, sys, time
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

positions = [67282064, 67282065, 67282069, 67282070]
POS0_SET = {p - 1 for p in positions}

def once(bam, tag):
    # one pass over the whole span; collect bases of every read at all positions
    lo = min(POS0_SET); hi = max(POS0_SET)
    cols = {}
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
            bq = aln.query_qualities[qp] if aln.query_qualities is not None else None
            cols.setdefault(rp, {})[id(aln)] = (aln.query_sequence[qp].upper(), bq, "-" if aln.is_reverse else "+", aln.reference_start)
    return cols

out = {}
for opener, tag in ((bam_access.open_tumor, "tumor"), (bam_access.open_normal, "normal")):
    cols, last = None, None
    for attempt in range(6):
        bam = opener()
        try:
            cols = once(bam, tag); break
        except Exception as e:
            last = e; cols = None
        finally:
            try: bam.close()
            except Exception: pass
        time.sleep(4)
    if cols is None:
        raise SystemExit(f"{tag} failed: {last}")
    by_read = {}
    for rp, reads in cols.items():
        for rid, (b, bq, st, rs) in reads.items():
            by_read.setdefault(rid, {"ref_start": rs})["p%d" % (rp + 1)] = b
    # classify reads at the variant locus
    res = {"base_counts": {}, "read_patterns": {}}
    for rp in POS0_SET:
        cnt = {}
        for rid, d in by_read.items():
            b = d.get("p%d" % (rp + 1))
            if b: cnt[b] = cnt.get(b, 0) + 1
        res["base_counts"]["p%d" % (rp + 1)] = cnt
    # pattern = tuple of bases at the 4 positions for reads covering the locus
    pat = {}
    for rid, d in by_read.items():
        key = (d.get("p67282064"), d.get("p67282065"), d.get("p67282069"), d.get("p67282070"))
        if key[0] is None: continue
        pat[str(key)] = pat.get(str(key), 0) + 1
    res["read_patterns"] = pat
    out[tag] = res

path = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0252/doublet_check.json"
with open(path, "w") as fh: json.dump(out, fh, indent=2)
print(json.dumps(out, indent=2))
