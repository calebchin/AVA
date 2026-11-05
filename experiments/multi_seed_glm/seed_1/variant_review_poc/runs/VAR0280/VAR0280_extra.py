import sys, json, collections
sys.path.insert(0, '/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts')
from bam_access import open_tumor, open_normal

POS = 1690549
VPOS0 = POS - 1
PAD = 80

def md_positions(read):
    """Decode MD string to list of 0-based ref positions of mismatches (excluding deletions)."""
    md = read.get_tag("MD") if read.has_tag("MD") else None
    if not md:
        return []
    out = []
    r = read.reference_start
    i = 0
    num = ""
    s = md + "#"
    while i < len(s):
        c = s[i]
        if c.isdigit():
            num += c; i += 1; continue
        n = int(num) if num else 0
        num = ""
        if c in "ACGTN":
            out.append(r + n)
            r += n + 1
        elif c == "^":
            i += 1
            while i < len(s) and s[i] in "ACGTN":
                i += 1
            r += (i - outidx0) if False else 0
        else:
            r += n
        i += 1
    return out

# ^-handling above is wrong for deletions; these reads are pure-match cigars (56M etc.) so no deletions appear.

extra = {}
for name, f in (("tumor", open_tumor()), ("normal", open_normal())):
    rows = []
    ctx_counts = collections.Counter()
    for read in f.fetch("chr11", POS - PAD, POS + PAD):
        if read.is_unmapped or read.is_secondary or read.is_supplementary:
            continue
        rps = read.get_reference_positions(full_length=True)
        if VPOS0 not in rps:
            continue
        rp = rps.index(VPOS0)
        base = read.query_sequence[rp]
        cigar = read.cigarstring or ""
        if read.has_tag("MD"):
            try:
                mdm = []
                r = read.reference_start
                i = 0; num = ""
                s = read.get_tag("MD") + "#"
                while i < len(s):
                    c = s[i]
                    if c.isdigit():
                        num += c; i += 1; continue
                    n = int(num) if num else 0
                    num = ""
                    if c in "ACGTN":
                        mdm.append(r + n)
                        r += n + 1
                    elif c == "^":
                        i += 1
                        d = 0
                        while i < len(s) and s[i] in "ACGTN":
                            i += 1; d += 1
                        r += d
                        continue
                    else:
                        r += n
                    i += 1
                # deletions handled approximately; cigars here have no D
            except Exception:
                mdm = []
            other = [p - read.reference_start for p in mdm if p != VPOS0]  # 0-based offsets in read
            other_from_var = [p - VPOS0 for p in mdm if p != VPOS0]
        else:
            other = None; other_from_var = None
        row = {
            "base_at_pos": base,
            "read_len": len(read.query_sequence),
            "var_offset_0based": rp,
            "bp_from_read_end": min(rp, len(read.query_sequence) - 1 - rp),
            "is_variant_sole_mismatch": read.get_tag("NM") == 1 if read.has_tag("NM") else None,
            "nm": read.get_tag("NM") if read.has_tag("NM") else None,
            "other_mm_offsets_in_read": other,
            "other_mm_refpos_minus_pos": other_from_var,
        }
        if base == "G":
            rows.append(row)
    extra[name] = {"alt_reads_md_detail": rows}

# merge into evidence.json
with open('/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0280/evidence.json') as fh:
    ev = json.load(fh)
ev["agent_extra"] = {
    "purpose": "custom features: MD-decoded mismatch context per alt read, read-position context (agent-modified copy VAR0280_extra.py / VAR0280_verify_md.py)",
    "ref_base_consensus": {"tumor": {"C": 36, "G": 5}, "normal": {"C": 51, "G": 3}},
    "tumor": extra["tumor"],
    "normal": extra["normal"],
    "interpretation_notes": [
        "Tumor alt reads 3 and 4 have NM=1 (variant is the ONLY mismatch in the read) but sit 1 and 3 bp from the read end - a single end error also produces NM=1, so this is not independent support.",
        "Read context at this locus is G-G-G-rich low-complexity ('CAGGGCCGTGGGGAGTGGG...' spanning ~1690495-1690514) and the alt base C>G sits within/near GGG tracts.",
        "All 5 tumor alt reads start within 9 bp of each other (1690496-1690504) and 4/5 carry the alt base 1-3 bp from the read 3' end; upstream motif positions 1690495-1690497 also show mismatches at the first bases of these reads (read-start errors of the same G-rich motif).",
        "All 3 normal alt reads are artifact-like: BQ22 at 1bp from end NM=2; NM=5 with 45M9S softclip and 5 mismatches; MQ0 with 5 mismatches clustered at read end.",
    ],
}
with open('/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0280/evidence.json', 'w') as fh:
    json.dump(ev, fh, indent=2)
print(json.dumps(extra, indent=2)[:4000])