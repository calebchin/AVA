#!/usr/bin/env python
"""Extra read-level context for VAR0331 (modified work, not the shared script).

Adds, via one pileup pass per handle (remote BAM-safe, no nested iterators):
  - background mismatch (NM) distribution of REF reads at the site
  - window noise scan +/-15bp: non-major-base burden per column
  - per-column calls of the ALT read(s) across the window (mismatch walk)
"""
import sys, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr7", 153045105, "C", "T"
POS0 = POS1 - 1
WINDOW = 15

def softclip_len(a):
    return sum(l for op, l in (a.cigartuples or []) if op == 4)

def pass_site(label):
    """Pileup at the site only: NM background + alt read names."""
    bam = bam_access.open_tumor() if label == "TUMOR" else bam_access.open_normal()
    ref_nms, alt_names, tot, dup = [], set(), 0, 0
    try:
        for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                              max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
            if col.reference_pos != POS0:
                continue
            for pr in col.pileups:
                a = pr.alignment
                tot += 1
                dup += 1 if a.is_duplicate else 0
                if a.is_secondary or a.is_supplementary or a.is_duplicate:
                    continue
                nm = int(a.get_tag("NM")) if a.has_tag("NM") else None
                qp = pr.query_position
                base = a.query_sequence[qp].upper() if (qp is not None and a.query_sequence) else None
                if base == REF and nm is not None:
                    ref_nms.append(nm)
                elif base == ALT:
                    alt_names.add(a.query_name)
    finally:
        bam.close()
    ref_nms.sort()
    n = len(ref_nms)
    bg = dict(n=n, median=(ref_nms[n // 2] if n else None),
              p95=(ref_nms[max(0, int(0.95 * (n - 1)))] if n else None),
              max=(ref_nms[-1] if n else None),
              frac_ge6=(round(sum(1 for v in ref_nms if v >= 6) / n, 3) if n else None))
    print(f"== {label} site ==")
    print("  reads@site=%d dup=%d  REF-read NM background: %s" % (tot, dup, json.dumps(bg)))
    print("  alt read names:", sorted(alt_names))
    return bg, alt_names

def pass_window(label, alt_names):
    """Pileup +/-15bp: per-column base counts (bq>=20, primary) + alt-read calls."""
    bam = bam_access.open_tumor() if label == "TUMOR" else bam_access.open_normal()
    counts, alt_calls = {}, {}
    nonmaj_tot = cov_tot = other_c2t = 0
    try:
        for col in bam.pileup(CHROM, POS0 - WINDOW, POS0 + WINDOW + 1, truncate=False,
                              stepper="nofilter", max_depth=1_000_000, min_base_quality=0):
            p1 = col.reference_pos + 1
            b = {}
            for pr in col.pileups:
                a = pr.alignment
                if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail:
                    continue
                qp = pr.query_position
                if qp is None or a.query_sequence is None:
                    continue
                base = a.query_sequence[qp].upper()
                bq = int(a.query_qualities[qp]) if a.query_qualities else 0
                if bq >= 20:
                    b[base] = b.get(base, 0) + 1
                if a.query_name in alt_names:
                    qlen = a.query_length or len(a.query_sequence)
                    alt_calls.setdefault(a.query_name, []).append(
                        dict(col=p1, base=base,
                             bq=(int(a.query_qualities[qp]) if a.query_qualities else None),
                             end_dist=min(qp, qlen - 1 - qp)))
            maj = max(b, key=b.get) if b else None
            depth = sum(b.values())
            if depth >= 10:
                nm_ = depth - (b.get(maj, 0) if maj else 0)
                counts[p1] = dict(depth=depth, nonmaj=nm_, maj=maj)
                if p1 != POS1:
                    nonmaj_tot += nm_
                    cov_tot += depth
    finally:
        bam.close()
    print(f"== {label} window (+/-{WINDOW}bp) ==")
    noisy = {p: v for p, v in sorted(counts.items()) if v["nonmaj"] > 0 and p != POS1}
    print("  cols with any non-major base:", [(p, v["maj"], v["nonmaj"], "/", v["depth"]) for p, v in list(noisy.items())[:20]])
    for name, calls in alt_calls.items():
        cs = sorted(calls, key=lambda c: c["col"])
        s = " ".join(f"{c['base']}{c['bq'] if c['bq'] is not None else ''}@{c['col']}(e{c['end_dist']})" for c in cs)
        print(f"  ALT read {name}: {s}")
    print(f"  window bg error rate: {nonmaj_tot}/{cov_tot} = {nonmaj_tot/cov_tot if cov_tot else 0:.5f}")
    return dict(counts=counts, alt_calls=alt_calls,
                window_err_rate=nonmaj_tot / cov_tot if cov_tot else None)

bg_t, alt_t = pass_site("TUMOR")
res_t = pass_window("TUMOR", alt_t)
bg_n, alt_n = pass_site("NORMAL")
res_n = pass_window("NORMAL", alt_n)

out = dict(tumor_ref_nm_bg=bg_t, normal_ref_nm_bg=bg_n,
           tumor_window=dict(colwise=res_t["counts"], alt_calls=res_t["alt_calls"],
                             window_err_rate=res_t["window_err_rate"]),
           normal_window=dict(colwise=res_n["counts"], alt_calls=res_n["alt_calls"],
                              window_err_rate=res_n["window_err_rate"]))
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0331/context_probe.json", "w") as fh:
    json.dump(out, fh, indent=2)
print("saved context_probe.json")