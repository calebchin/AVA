"""VAR0002 extra read-level features (my private copy; shared script untouched).

Derived features:
  - read-pair status (read1/read2), mate positions, fragment (template) length
  - exact offset of variant base within each alt read (from both ends) + full read NM details per read
  - per-alt-read mismatch positions across a +-150bp window (misalignment / local-context check)
  - wider-window pileup: any other low-frequency non-ref alleles within +-100bp in tumor/normal
    (a local-mappability artifact usually brings neighbours along)
  - ref-read NM distribution at the locus (is NM=1 on alt reads just the variant itself?)
  - strand of alt vs ref reads restricted to reads overlapping the base
Run with -I and absolute paths only.
"""
import sys, os, json, collections

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal  # noqa: E402

CHROM, POS, REF, ALT = "chr11", 132583025, "G", "A"
POS0 = POS - 1          # 0-based
VW = 150                # window for per-read mismatch scan
PW = 100                # window for neighbouring low-VAF scan


def sample_features(sam):
    out = {}
    # --- locus reads, full detail ---
    locus = []
    for r in sam.fetch(CHROM, POS0, POS0 + 1):
        if r.is_unmapped or r.is_secondary or r.is_supplementary:
            continue
        seq = r.query_sequence
        quals = r.query_qualities
        # translate reference pos -> query index
        qpos = None
        for qp, rp in r.get_aligned_pairs():
            if rp == POS0:  # rp is 0-based, POS0 = POS-1 is 0-based
                qpos = qp
                break
        if qpos is None:
            continue
        base = seq[qpos]
        bq = quals[qpos]
        offset_from_start = qpos
        offset_from_end = r.query_length - 1 - qpos
        reads2 = r.is_read2
        # mismatch positions of this read within window
        mism = []
        try:
            refseq = r.get_reference_sequence().upper()
            qseq = r.query_sequence.upper()
            for i, (qp, rp) in enumerate(r.get_aligned_pairs(matches_only=True)):
                if rp is None or not (POS0 - VW <= rp <= POS0 + VW):
                    continue
                if qseq[qp] != refseq[qp]:
                    mism.append((rp + 1, qseq[qp], refseq[qp]))
        except Exception as e:
            mism = [("err", str(e), "")]
        other_than_variant = [(p, a, rr) for (p, a, rr) in mism if not (p == POS and a.upper() == ALT)]
        locus.append(dict(
            name=r.query_name, strand="-" if r.is_reverse else "+",
            read2=reads2, mq=r.mapping_quality, bq=bq, base=base,
            off_start=offset_from_start, off_end=offset_from_end,
            tlen=r.template_length,
            mate_start=(r.next_reference_start + 1) if r.next_reference_start >= 0 else None,
            mate_chr=None if r.next_reference_id < 0 else sam.get_reference_name(r.next_reference_id),
            proper=r.is_proper_pair, dup=r.is_duplicate,
            NM=r.get_tag("NM") if r.has_tag("NM") else None,
            n_mismatch_in_window=len(mism),
            n_mismatch_excl_variant=len(other_than_variant),
            mismatch_positions_excl_variant=[m[0] for m in other_than_variant],
            start=r.reference_start + 1,
        ))
    alt = [x for x in locus if x["base"] == ALT]
    ref = [x for x in locus if x["base"] == REF]
    out["n_alt_reads_detail"] = len(alt)
    out["alt_reads"] = alt
    out["ref_NM_counter"] = collections.Counter(x["NM"] for x in ref)
    out["ref_read2_frac"] = round(sum(x["read2"] for x in ref) / max(1, len(ref)), 3)
    out["alt_read2_count"] = sum(x["read2"] for x in alt)
    # mate-pair / fragment: are alt reads mates of ref reads (same template)?
    alt_names = {x["name"] for x in alt}
    out["alt_read_names"] = sorted(alt_names)
    out["alt_tlen"] = [x["tlen"] for x in alt]
    out["alt_mate_pos"] = [(x["mate_chr"], x["mate_start"]) for x in alt]
    out["alt_mates_among_ref_reads"] = sorted(x["name"] for x in alt
                                              if x["name"].rsplit("/", 1)[0] in
                                              {y["name"].rsplit("/", 1)[0] for y in ref})

    # --- neighbouring-allele scan within +-PW bp: ONE fetch, manual pileup ---
    # per-position: (depth, Counter of bases, counter of non-primary NM-ish mapq0)
    win_lo, win_hi = POS0 - PW, POS0 + PW  # 0-based inclusive-exclusive window
    per_pos = {}
    for r in sam.fetch(CHROM, win_lo, win_hi):
        if r.is_unmapped or r.is_duplicate or r.is_secondary or r.is_supplementary:
            continue
        qseq = r.query_sequence.upper()
        for qp, rp in r.get_aligned_pairs(matches_only=True):
            if rp is None or not (win_lo <= rp < win_hi):
                continue
            d = per_pos.setdefault(rp, [0, collections.Counter()])
            d[0] += 1
            d[1][qseq[qp]] += 1
    nb = []
    for rp, (depth, counts) in sorted(per_pos.items()):
        p1 = rp + 1
        top = counts.most_common()
        if not top or depth == 0:
            continue
        refb = top[0][0]
        for b, c in top[1:]:
            if c == 0:
                continue
            vaf = c / depth
            if vaf >= 0.03 and c >= 2 and not (p1 == POS and b == ALT):
                nb.append(dict(pos=p1, ref=refb, alt=b, count=c, depth=depth,
                               vaf=round(vaf, 3)))
    out["neighbour_minor_alleles_pm%d_bp" % PW] = nb
    out["neighbour_site_depth"] = per_pos.get(POS0, [0, {}])[0]
    out["neighbour_window_depths"] = {rp + 1: v[0] for rp, v in sorted(per_pos.items())}
    return out


def main():
    res = {"tumor": {}, "normal": {}}
    t = open_tumor()
    res["tumor"] = sample_features(t)
    n = open_normal()
    res["normal"] = sample_features(n)
    t.close(); n.close()
    path = "/Users/calebrin/Projects/AVA/tmp.json"
    path = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0002/evidence.json"
    with open(path) as f:
        base = json.load(f)
    base["extra_features"] = res
    with open(path, "w") as f:
        json.dump(base, f, indent=2)
    # compact stdout summary
    for s in ("tumor", "normal"):
        r = res[s]
        print("== %s ==" % s)
        print(" ref NM counter:", dict(r["ref_NM_counter"]), " read2 frac:", r["ref_read2_frac"])
        print(" alt read detail:")
        for a in r["alt_reads"]:
            print("   ", {k: a[k] for k in ("name", "strand", "read2", "mq", "bq",
                                            "off_start", "off_end", "tlen", "NM",
                                            "n_mismatch_excl_variant",
                                            "mismatch_positions_excl_variant", "start")})
        print(" alt mate positions:", r["alt_mate_pos"], " tlen:", r["alt_tlen"])
        print(" neighbours(>=3% & >=2 reads):", r["neighbour_minor_alleles_pm%d_bp" % PW])
    print("extra features merged into evidence.json")


if __name__ == "__main__":
    main()