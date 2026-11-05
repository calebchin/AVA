import sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access

REF = {127619568: "T", 127619572: "A", 127619573: "G", 127619598: "G",
       127619620: "A", 127619638: "C", 127619657: "T"}
SITES = sorted(REF)
minP0, maxP0 = SITES[0] - 1, SITES[-1]
for tag, opener in (("TUMOR", bam_access.open_tumor), ("NORMAL", bam_access.open_normal)):
    bam = opener()
    rows = {}
    for col in bam.pileup("chr3", minP0, maxP0, stepper="nofilter", max_depth=100000,
                          min_base_quality=0, ignore_overlaps=False):
        p1 = col.reference_pos + 1
        for pr in col.pileups:
            a = pr.alignment
            if a.is_secondary or a.is_supplementary or a.is_duplicate or a.is_qcfail: continue
            if pr.query_position is None or a.query_sequence is None or a.query_qualities is None: continue
            r = rows.setdefault(a.query_name, {"sites": {}})
            r["sites"][p1] = (a.query_sequence[pr.query_position].upper(),
                              int(a.query_qualities[pr.query_position]))
            r["mq"] = int(a.mapping_quality)
            r["rev"] = a.is_reverse
            r["start"] = int(a.reference_start)
            r["mate"] = (int(a.next_reference_start), "chr" + str(a.next_reference_id + 0))
            r["isize"] = a.template_length
    bam.close()
    # rebuild: which query names carry the non-ref base at 598 or any other site
    altsite_reads = collections.defaultdict(list)
    for name, r in rows.items():
        for p1 in SITES:
            if p1 in r["sites"] and r["sites"][p1][0] != REF[p1]:
                b = r["sites"][p1][0]
                altsite_reads[p1].append((name[:40], b, r["sites"][p1][1], r["mq"], r["rev"],
                                          r["start"], r["isize"]))
    for p1 in SITES:
        lst = altsite_reads[p1]
        print(f"{tag} pos {p1}: n_divergent={len(lst)}")
        for e in lst:
            print("   ", e)
    # templates (pair grouping) for reads diverging anywhere except... and for 598
    def templates(lst):
        return sorted({(e[5], abs(e[6])) for e in lst})
    for p1 in SITES:
        print(f"{tag} pos {p1}: divergent templates (start,isize): {templates(altsite_reads[p1])}")
    print()