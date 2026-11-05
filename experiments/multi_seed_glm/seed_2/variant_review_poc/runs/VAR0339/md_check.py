"""Verify window mismatch pattern: NM tags, MD strings, and CIGARs for reads at VAR0339."""
import sys, collections, json
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS = "chr17", 40294636
LO, HI = POS - 10, POS + 10

def probe(bam, name):
    nms = []
    cigar_counter = collections.Counter()
    md_samples = []
    read_lens = collections.Counter()
    for read in bam.fetch(CHROM, LO - 1, HI):
        if read.is_secondary or read.is_supplementary:
            continue
        nm = read.get_tag("NM") if read.has_tag("NM") else None
        md = read.get_tag("MD") if read.has_tag("MD") else None
        nms.append(nm)
        cigar_counter[read.cigarstring] += 1
        read_lens[read.query_length] += 1
        if len(md_samples) < 4:
            md_samples.append({"name": read.query_name, "strand": "-" if read.is_reverse else "+",
                               "NM": nm, "MD": md, "cigar": read.cigarstring, "len": read.query_length})
    dist = collections.Counter(nms)
    print(f"--- {name} ---")
    print("NM distribution:", dict(sorted(dist.items(), key=lambda kv: (kv[0] is None, kv[0] or 0))))
    print("read lengths:", dict(read_lens))
    print("top cigars:", cigar_counter.most_common(5))
    for m in md_samples:
        print("  MD:", json.dumps(m))
    # count positions where >=90% of reads mismatch per MD
    # MD string parse: mismatches are letters, matches are numbers
    return dist

t = open_tumor(); n = open_normal()
probe(t, "TUMOR")
probe(n, "NORMAL")
t.close(); n.close()