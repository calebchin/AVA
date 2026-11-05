"""Merge custom per-read features into evidence.json and write final evidence file."""
import json, os

HERE = os.path.dirname(os.path.abspath(__file__))

with open(os.path.join(HERE, "evidence.json")) as f:
    ev = json.load(f)
with open(os.path.join(HERE, "custom_summary.json")) as f:
    cs = json.load(f)

slim = {}
for sample, d in cs.items():
    slim[sample] = {}
    for k in ("ALT", "REF"):
        dd = d[k]
        slim[sample][k.lower() + "_pair_profile"] = {
            "n": dd["n"],
            "proper_pair_frac": dd["proper_frac"],
            "mapq_median": dd["mapq_median"],
            "mapq_lt20": dd["mapq_lt20"],
            "nm_median": dd["nm_median"],
            "duplicates": dd["dups"],
            "mate_within_1kb": dd["mate_within_1kb"],
            "top_cigars": dd["cigars"],
        }
    slim[sample]["alt_mate_positions_chrom_pos"] = sorted(
        {r["mate_pos"] for r in d["ALT"]["read_table"] if not (
            abs((r["mate_pos"] or 0) - POS) <= 1000)}
    ) if False else None

# list alt-read mate positions that are NOT near the locus (discordant)
def discordant_mates(read_table, pos1):
    out = []
    for r in read_table:
        mp = r.get("mate_pos")
        if mp and abs(mp - pos1) > 1000:
            out.append(mp)
    return out

POS = 84428650
for sample, d in cs.items():
    slim[sample]["alt_discordant_mate_positions"] = discordant_mates(d["ALT"]["read_table"], POS)
    slim[sample]["alt_pair_profiles_n"] = d["ALT"]["n"]
    slim[sample]["ref_pair_profiles_n"] = d["REF"]["n"]

ev["derived_custom_features"] = {
    "note": "From VAR0277_custom.py: pysam pileup (nofilter), ref-vs-alt per-read pair/mate/NM/MQ comparison; mates' mapped positions examined to detect off-locus (misaligned) fragment origin.",
    "pairs": slim,
    "alt_mate_chrom_clue": "Most tumor/normal alt-read mates map to chr5 positions 68,395,7XX-63,2XX (~77.6 Mb away) or to chr1:179.5M, chr9:94.7M, chr3:26.7M, chr4:42.7M, chr7:7.8M, chr16:163.2M, chr8:78.4M -- far off-locus, while ref mates are all within 1 kb.",
}

with open(os.path.join(HERE, "evidence.json"), "w") as f:
    json.dump(ev, f, indent=1)
print("evidence.json updated; alt discordant mates tumor=%d normal=%d" % (
    len(slim["tumor"]["alt_discordant_mate_positions"]),
    len(slim["normal"]["alt_discordant_mate_positions"])))