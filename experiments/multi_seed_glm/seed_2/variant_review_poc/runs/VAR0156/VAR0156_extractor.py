"""Extra read-level views for VAR0156 chr5:158420232 A>C. Read-only.
Adds vs the shared extractor:
  - alt base cycle position (distance from 5'/3' read end in read coords)
  - alt/other base counts in a 41bp window (context contamination check)
  - alt-vs-ref fragment-start overlap (same-fragment-family artifact check)
  - per-base counts across the 11bp window, from every read
"""
import sys, json, statistics as st, time
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CHROM, POS, REF, ALT = "chr5", 158420232, "A", "C"
POSL = POS - 1
WINDOW = 60

def is_primary(r):
    return not (r.is_unmapped or r.is_secondary or r.is_supplementary
                or r.is_duplicate or r.is_qcfail or (r.flag & 0x200))

def analyze(open_fn, name):
    out = {"sample": name}
    it = []
    for attempt in range(15):
        try:
            bam = open_fn()
            it = list(bam.fetch(CHROM, POSL - WINDOW, POSL + WINDOW))
            covered = any(POSL in {refp: q for q, refp in r.get_aligned_pairs(matches_only=True)} for r in it)
            if it and covered:
                break
        except Exception as e:
            if attempt == 14:
                out["error"] = f"fetch failed after retries: {e}"
                return out
        out.setdefault("retries", 0)
        out["retries"] += 1
        time.sleep(4)
    if not it:
        out["error"] = "fetch returned no reads"
        return out
    cycle5 = []          # distance of alt base from 5'-most aligned query coord
    starts = {"ref": [], "alt": [], "other": []}
    win = {}             # pos0 -> {base: count} over 11bp window
    other_alts = {}      # pos0 -> count of reads where base != ref at window pos
    for r in it:
        if not is_primary(r):
            continue
        # get_aligned_pairs yields (query_pos0, ref_pos0) -> build ref->query map
        pairs = {refp: qpos for qpos, refp in r.get_aligned_pairs(matches_only=True)}
        b = pairs.get(POSL)
        if b is None:
            continue
        qb = r.query_sequence[b]
        typ = "alt" if qb == ALT else ("ref" if qb == REF else "other")
        if typ != "other":
            starts[typ].append(r.reference_start)
        if typ == "alt":
            cycle5.append(b - r.query_alignment_start)
        # 11bp window base counts
        for p in range(POSL - 5, POSL + 6):
            q2 = pairs.get(p)
            if q2 is None:
                continue
            d = win.setdefault(p, {})
            d[r.query_sequence[q2]] = d.get(r.query_sequence[q2], 0) + 1
    n_ref, n_alt = len(starts["ref"]), len(starts["alt"])
    out["reads_at_site"] = {"ref": n_ref, "alt": n_alt,
                        "other_nonindel": len(starts["other"])}
    out["alt_cycle_from_5prime"] = {
        "n": len(cycle5), "min": min(cycle5) if cycle5 else None,
        "median": st.median(cycle5) if cycle5 else None,
        "max": max(cycle5) if cycle5 else None}
    out["distinct_fragments"] = {
        "ref": len(set(starts["ref"])), "alt": len(set(starts["alt"]))}
    ref_starts = set(starts["ref"]); alt_starts = set(starts["alt"])
    out["alt_fragments_also_seen_ref_at_site"] = len(ref_starts & alt_starts)
    out["window_11bp"] = {str(p + 1): d for p, d in sorted(win.items())}
    return out

def main():
    rep = {"locus": f"{CHROM}:{POS} {REF}>{ALT}",
           "note": "counts use all primary reads; cycle pos = distance from first aligned base (ref-forward orientation)"}
    for fn, nm in ((bam_access.open_tumor, "tumor"), (bam_access.open_normal, "normal")):
        rep[nm] = analyze(fn, nm)
    print(json.dumps(rep, indent=2, default=str))

if __name__ == "__main__":
    main()