"""Decisive cross-tab: base at chr5:84428650 vs mate location, MQ, NM, for every primary read spanning the position."""
import sys, collections
from collections import Counter
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, VPOS = "chr5", 84428650

def base_at(r, vpos):
    for q, p in r.get_aligned_pairs(matches_only=True):
        if p == vpos - 1:
            return r.query_sequence[q]
    return None

def crosstab(fh, name):
    print(f"===== {name} =====")
    reads = list(fh.fetch(CHROM, VPOS - 1, VPOS))
    tab = []
    for r in reads:
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.is_duplicate:
            continue
        b = base_at(r, VPOS)
        if b is None:
            continue
        mate = fh.get_reference_name(r.next_reference_id) if r.next_reference_id >= 0 else "unmapped"
        if mate != CHROM: mate = "off:" + mate
        tab.append({"base": b, "mate": mate, "mq": r.mapping_quality,
                    "nm": r.get_tag("NM") if r.has_tag("NM") else -1,
                    "prop": r.is_proper_pair, "name": r.query_name})
    ct = Counter((t["base"], t["mate"] == CHROM or t["mate"] == "off:" + CHROM) for t in tab)
    cross = Counter()
    for t in tab:
        cross[(t["base"], "same" if t["mate"] == CHROM else "off") ] += 1
    print("base x mate-same/off:", dict(cross))
    # details
    for t in tab:
        if t["base"] != "A":
            print(f"  non-ref base {t['base']}: {t['name']} mate={t['mate']} mq={t['mq']} nm={t['nm']} prop={t['prop']}")
    # ref-read quality stats
    refs = [t for t in tab if t["base"] == "A"]
    print(f"ref reads: n={len(refs)} mq med={sorted(x['mq'] for x in refs)[len(refs)//2]} nm_mean={sum(x['nm'] for x in refs)/len(refs):.2f}")

crosstab(open_tumor(), "TUMOR")
crosstab(open_normal(), "NORMAL")

# Also: inspect mates of the off-chromosome alt reads in the NORMAL at chr15 region
print("===== chr15 mate region inspection (NORMAL) =====")
fh = open_normal()
# collect off-chr alt reads
reads = list(fh.fetch(CHROM, VPOS - 1, VPOS))
targets = []
for r in reads:
    if r.is_unmapped or r.is_secondary or r.is_supplementary:
        continue
    if base_at(r, VPOS) == "G" and r.next_reference_id != r.reference_id and r.next_reference_id >= 0:
        targets.append(r)
print(f"off-chr alt reads (normal): {len(targets)}")
for r in targets:
    mchr = fh.get_reference_name(r.next_reference_id)
    print(f"  {r.query_name}: chr5 read mq={r.mapping_quality} nm={r.get_tag('NM') if r.has_tag('NM') else '-'} | mate {mchr}:{r.next_reference_start}")