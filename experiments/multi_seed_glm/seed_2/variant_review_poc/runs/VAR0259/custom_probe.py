"""Custom probe for VAR0259 chr2:54913691 G>T (pileup-based, mirrors shared extractor).

Derives, beyond the shared extractor:
  * NM distribution of REF reads at the locus (baseline for the alt reads' NM)
  * NM profile of ALT reads, per-read context (cigar, template length, mate)
  * strand split for REF at the same primary filter
Run many attempts until the remote stream yields reads (transient 'truncated file').
"""
import sys, json, statistics, time
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr2", 54913691, "G", "T"
p0 = POS - 1

def _collect_once(fh):
    reads = []
    for col in fh.pileup(CHROM, p0, p0 + 1, truncate=True, stepper="nofilter",
                         max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != p0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            if qpos is None or aln.query_sequence is None:
                continue
            try:
                nm = int(aln.get_tag("NM"))
            except KeyError:
                nm = None
            reads.append(dict(
                base=aln.query_sequence[qpos].upper(),
                is_rev=bool(aln.is_reverse), is_dup=bool(aln.is_duplicate),
                is_sec=bool(aln.is_secondary or aln.is_supplementary),
                is_qcfail=bool(aln.is_qcfail), nm=nm, qpos=qpos,
            ))
    fh.close()
    def prim(r):
        return not (r["is_sec"] or r["is_dup"] or r["is_qcfail"])
    ref = [r["nm"] for r in reads if r["base"] == REF]
    ref = [x for x in ref if x is not None]
    altf = sum(1 for r in reads if r["base"] == ALT and not r["is_rev"])
    altr = sum(1 for r in reads if r["base"] == ALT and r["is_rev"])
    reff = sum(1 for r in reads if r["base"] == REF and not r["is_rev"] and prim(r))
    refr = sum(1 for r in reads if r["base"] == REF and r["is_rev"] and prim(r))
    return dict(
        n_seen=len(reads), ref_fwd=reff, ref_rev=refr, alt_fwd=altf, alt_rev=altr,
        nm_ref_med=(statistics.median(ref) if ref else None),
        nm_ref_mean=(round(statistics.mean(ref), 2) if ref else None),
        nm_ref_hist={k: ref.count(k) for k in sorted(set(ref))},
        alt_read_rows=[{
            "base": r["base"], "strand": "-" if r["is_rev"] else "+", "nm": r["nm"],
            "qpos": r["qpos"], "dup": r["is_dup"], "sec": r["is_sec"], "qcfail": r["is_qcfail"]}
            for r in reads if r["base"] == ALT],
    ), len(ref) + altf + altr, (altf + altr, reff + refr)

def collect(open_fn, tries=12):
    last = None
    for attempt in range(tries):
        try:
            res, total, (na, nr) = _collect_once(open_fn())
            res["fetch_attempts"] = attempt + 1
            if nr > 50:
                return res
            last = res
            time.sleep(3 + attempt * 3)
        except Exception as e:
            last = {"error": f"{type(e).__name__}: {e}", "fetch_attempts": attempt + 1}
            time.sleep(3 + attempt * 3)
    return last

out = {"tumor": collect(open_tumor), "normal": collect(open_normal)}
path = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0259/custom_probe_result.json"
with open(path, "w") as f:
    json.dump(out, f, indent=1)
print(json.dumps(out, indent=1))