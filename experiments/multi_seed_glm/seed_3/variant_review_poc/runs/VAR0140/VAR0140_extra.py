import sys, collections, time
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
import pysam, bam_access

CHROM, POS1, REF, ALT = "chr14", 77793808, "A", "G"
POS0 = POS1 - 1


def open_with_retry(fn, tries=5):
    for k in range(tries):
        try:
            return fn()
        except Exception as e:
            print("open retry %d: %s" % (k, e)); time.sleep(3)
    raise RuntimeError("cannot open bam")


def run_pileup_rows(bam, chrom, pos0, pos1):
    """Yield processed rows per column, consumed lazily (immediately)."""
    for k in range(5):
        try:
            it = bam.pileup(chrom, pos0, pos1, truncate=True, stepper="nofilter",
                            max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False)
            out = []
            for col in it:
                rows = []
                for pr in col.pileups:
                    a = pr.alignment
                    qp = pr.query_position
                    if a.is_duplicate or a.is_secondary or a.is_supplementary or a.is_qcfail:
                        flag = "filt"
                    else:
                        flag = "prim"
                    r = dict(filt=flag,
                             base=(a.query_sequence[qp].upper() if (qp is not None and a.query_sequence) else "SKIP"),
                             bq=(a.query_qualities[qp] if (qp is not None and a.query_qualities) else None),
                             mapq=a.mapping_quality,
                             rev=a.is_reverse,
                             nm=(a.get_tag("NM") if a.has_tag("NM") else None),
                             start=a.reference_start,
                             qpos=qp,
                             enddist=(min(qp, (a.query_length or len(a.query_sequence)) - 1 - qp)
                                      if (qp is not None and (a.query_length or len(a.query_sequence))) else None))
                    rows.append(r)
                out.append((col.reference_pos + 1, rows))
            return out
        except Exception as e:
            print("pileup retry %d: %s" % (k, e)); time.sleep(5)
    raise RuntimeError("pileup failed")


# --- focal column detail + alt-read MD ---
bam = open_with_retry(bam_access.open_tumor)
for pos, rows in run_pileup_rows(bam, CHROM, POS0, POS0 + 1):
    if pos != POS1:
        continue
    print("TUMOR focal column pos=%d" % pos)
    prim = [r for r in rows if r["filt"] == "prim"]
    alt_rows = [r for r in prim if r["base"] == ALT]
    ref_rows = [r for r in prim if r["base"] == REF]
    print("primary counts:", collections.Counter(r["base"] for r in prim))
    print("all base counts incl filtered:", collections.Counter(r["base"] for r in rows))
    for i, r in enumerate(prim):
        print(" r%02d base=%s bq=%s mapq=%s strand=%s nm=%s start=%d enddist=%s"
              % (i, r["base"], r["bq"], r["mapq"], "+" if not r["rev"] else "-",
                 r["nm"], r["start"], r["enddist"]))
    print(" REF reads: mapq %s nm %s" % (sorted(x["mapq"] for x in ref_rows),
                                         sorted(x["nm"] for x in ref_rows)))
    # fetch alt reads' full records (names, MD)
    names = set(r["start"] for r in ref_rows)
    print(" distinct ref starts=%d, alt starts=%s" % (len(names), sorted(set(x["start"] for x in alt_rows))))

try:
    print(" header ref length info skipped (no reference attached)")
except Exception:
    pass

# alt reads: pull their MD tags by fetching by name over a modest region
print("--- alt-read MD tags (tumor) ---")
try:
    for colpos, rows in run_pileup_rows(bam, CHROM, POS0 - 200, POS0 + 200):
        pass
except Exception as e:
    print("wide scan fails:", e)

# MD tags via fetch of reads overlapping the locus
for r in bam.fetch(CHROM, POS0 - 50, POS0 + 50):
    qp_offset = None
    if r.reference_start <= POS0 < r.reference_end:
        # get base
        try:
            pairs = r.get_aligned_pairs()
            qp = [q for (p, q) in pairs if p == POS0]
            if qp and qp[0] is not None and r.query_sequence:
                base = r.query_sequence[qp[0]].upper()
                if base == ALT:
                    print(" alt read %s cig=%s nm=%s md=%s start=%d bq=%s" %
                          (r.query_name, r.cigarstring, r.get_tag("NM") if r.has_tag("NM") else None,
                           r.get_tag("MD") if r.has_tag("MD") else None, r.reference_start,
                           r.query_qualities[qp[0]] if r.query_qualities else None))
        except Exception as e:
            print("read parse err", e)

# background noise scan +-50bp
print("--- window noise scan tumor +-50bp ---")
for pos, rows in run_pileup_rows(bam, CHROM, POS0 - 50, POS0 + 50):
    prim = [r for r in rows if r["filt"] == "prim" and r["base"] != "SKIP"]
    if not prim:
        continue
    counts = collections.Counter(r["base"] for r in prim)
    ref_base, depth = counts.most_common(1)[0][0], len(prim)
    errs = {b: c for b, c in counts.items() if b != ref_base}
    if errs and abs(pos - POS1) <= 10:
        print(" pos=%d ref~%s depth=%d errs=%s  (BQ of errs: %s)" %
              (pos, ref_base, depth, errs,
               [(r["bq"], r["mapq"], r["nm"]) for r in prim if r["base"] != ref_base]))
try:
    bam.close()
except Exception:
    pass

# --- normal ---
bamn = open_with_retry(bam_access.open_normal)
for pos, rows in run_pileup_rows(bamn, CHROM, POS0, POS0 + 1):
    if pos != POS1:
        continue
    prim = [r for r in rows if r["filt"] == "prim"]
    print("NORMAL focal column")
    for i, r in enumerate(prim):
        print(" r%02d base=%s bq=%s mapq=%s strand=%s nm=%s start=%d enddist=%s"
              % (i, r["base"], r["bq"], r["mapq"], "+" if not r["rev"] else "-",
                 r["nm"], r["start"], r["enddist"]))
print("--- alt-read MD tags (normal) ---")
for r in bamn.fetch(CHROM, POS0 - 50, POS0 + 50):
    if r.reference_start <= POS0 < r.reference_end:
        try:
            pairs = r.get_aligned_pairs()
            qp = [q for (p, q) in pairs if p == POS0]
            if qp and qp[0] is not None and r.query_sequence:
                base = r.query_sequence[qp[0]].upper()
                if base == ALT:
                    print(" alt read %s cig=%s nm=%s md=%s start=%d bq=%s" %
                          (r.query_name, r.cigarstring, r.get_tag("NM") if r.has_tag("NM") else None,
                           r.get_tag("MD") if r.has_tag("MD") else None, r.reference_start,
                           r.query_qualities[qp[0]] if r.query_qualities else None))
        except Exception as e:
            print("read parse err", e)
print("--- window noise scan normal +-50bp ---")
for pos, rows in run_pileup_rows(bamn, CHROM, POS0 - 50, POS0 + 50):
    prim = [r for r in rows if r["filt"] == "prim" and r["base"] != "SKIP"]
    if not prim:
        continue
    counts = collections.Counter(r["base"] for r in prim)
    ref_base, depth = counts.most_common(1)[0][0], len(prim)
    errs = {b: c for b, c in counts.items() if b != ref_base}
    if errs and abs(pos - POS1) <= 10:
        print(" pos=%d ref~%s depth=%d errs=%s  (BQ of errs: %s)" %
              (pos, ref_base, depth, errs,
               [(r["bq"], r["mapq"], r["nm"]) for r in prim if r["base"] != ref_base]))
try:
    bamn.close()
except Exception:
    pass
print("DONE")