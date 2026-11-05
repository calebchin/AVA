import sys, collections, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM = "chr7"
SITE = 53260314  # 1-based C>T
WINDOW_LO = 53260300
WINDOW_HI = 53260330

def reads_window(bam, label):
    print("=====", label, "=====")
    reads_at_site = []
    for read in bam.fetch(CHROM, SITE - 1, SITE):
        if read.is_unmapped or read.is_secondary or read.is_supplementary:
            continue
        pairs = dict((rpos, qpos) for (qpos, rpos) in read.get_aligned_pairs(matches_only=True))
        if (SITE - 1) not in pairs:
            continue
        q = pairs[SITE - 1]
        obs_site = read.query_sequence[q]
        # collect read bases+qual at every window position
        prof = {}
        for rpos in range(WINDOW_LO - 1, WINDOW_HI):
            if rpos in pairs:
                qp = pairs[rpos]
                prof[rpos + 1] = (read.query_sequence[qp], read.query_qualities[qp])
        alt_positions = sorted(p for p, (b, _) in prof.items() if b not in ("C",) and p in range(WINDOW_LO, WINDOW_HI))
        # count total mismatches within whole read via NM
        nm = read.get_tag("NM") if read.has_tag("NM") else None
        rec = dict(qname=read.query_name, read1=bool(read.is_read1), strand="-" if read.is_reverse else "+",
                   start=read.reference_start + 1, end=read.reference_end, rlen=read.query_length,
                   mapq=read.mapping_quality, site_obs=obs_site,
                   site_bq=read.query_qualities[pairs[SITE - 1]],
                   nm=nm, alt_profile=alt_positions)
        reads_at_site.append(rec)
        if obs_site == "T" or (nm or 0) >= 3:
            print(json.dumps(rec))
    print("-- summary of reads overlapping site --")
    print("n=", len(reads_at_site), " T at site:", sum(1 for r in reads_at_site if r["site_obs"] == "T"))
    # neighbor alts: which reads carry alt at 312,316,317,318
    for pos in (53260312, 53260313, 53260315, 53260316, 53260317, 53260318):
        sup = [r["qname"][-8:] + ("(T@site)" if r["site_obs"] == "T" else "(ref@site)") for r in reads_at_site if pos in r["alt_profile"] and r["alt_profile"][pos][0] == "T"] if False else [r for r in reads_at_site if r["alt_profile"].get(pos, ("X",))[0] == "T"]
        print(f"  pos {pos}: {len(sup)} reads with T:", [(r["read1"], r["start"], r["rlen"], r["site_obs"]) for r in sup])

reads_window(open_tumor(), "TUMOR")
# normal check for any alt-ish read overlapping site
t = open_normal()
for read in t.fetch(CHROM, SITE - 1, SITE):
    if read.is_unmapped or read.is_secondary or read.is_supplementary:
        continue
    pairs = dict((rpos, qpos) for (qpos, rpos) in read.get_aligned_pairs(matches_only=True))
    if (SITE - 1) in pairs:
        q = pairs[SITE - 1]
        if read.query_sequence[q] != "C":
            print("NORMAL non-C at site:", read.query_name, read.query_sequence[q])