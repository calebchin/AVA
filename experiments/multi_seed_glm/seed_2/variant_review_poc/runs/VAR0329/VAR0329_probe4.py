"""Probe 4: mean depth per 20bp bin, tumor vs normal, +/-200bp."""
import sys, statistics, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS = "chr3", 116128879
POS0 = POS - 1
HALF = 200

def depthprofile(bam, tag):
    depths = {}
    for col in bam.pileup(CHROM, POS0-HALF, POS0+HALF+1, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        n = sum(1 for pr in col.pileups
                if not (pr.alignment.is_secondary or pr.alignment.is_supplementary
                        or pr.alignment.is_duplicate or pr.alignment.is_qcfail)
                and pr.query_position is not None)
        depths[col.reference_pos] = n
    vals = [(p, depths.get(p, 0)) for p in range(POS0-HALF, POS0+HALF+1)]
    fl = [v for p, v in vals if v > 0]
    print(f"{tag}: mean={statistics.mean(fl):.1f} med={statistics.median(fl)} min={min(fl)} "
          f"frac_zero={sum(1 for _,v in vals if v==0)/len(vals):.2f}")
    for chunk in range(0, len(vals), 50):
        row = [f"{vals[i][0]-POS0:+d}{('c' if vals[i][1]>0 else '')}:{vals[i][1]}" for i in range(chunk, min(chunk+50, len(vals)), 5)]
        print("   ", " ".join(row))
    return depths

t = open_tumor(); dt = depthprofile(t, "TUMOR"); t.close()
n = open_normal(); dn = depthprofile(n, "NORMAL"); n.close()

# per-position alt-allele scan across wider window in NORMAL: any G at all?
nbase = {}
for col in n.pileups if False else []:
    pass
