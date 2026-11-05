import sys
sys.path.insert(0, '/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts')
from bam_access import open_tumor, open_normal
POS = 1690549
VPOS0 = POS - 1
for name, f in (("tumor", open_tumor()), ("normal", open_normal())):
    print("==", name)
    for read in f.fetch("chr11", POS - 80, POS + 20):
        if read.is_unmapped or read.is_secondary or read.is_supplementary:
            continue
        rps = read.get_reference_positions(full_length=True)
        if VPOS0 not in rps:
            continue
        rp = rps.index(VPOS0)
        base = read.query_sequence[rp]
        if base != "G":
            continue
        first5 = read.query_sequence[:5]
        last5 = read.query_sequence[-5:]
        bq = read.query_qualities
        print(read.query_name, "strand", "+" if not read.is_reverse else "-",
              "start1", read.reference_start + 1, "len", len(read.query_sequence),
              "varBQ", int(bq[rp]), "varOffset(0-based)", rp,
              "MD", read.get_tag("MD") if read.has_tag("MD") else None,
              "NM", read.get_tag("NM") if read.has_tag("NM") else None,
              "first20", read.query_sequence[:20], "bq0-4", [int(b) for b in bq[:5]])