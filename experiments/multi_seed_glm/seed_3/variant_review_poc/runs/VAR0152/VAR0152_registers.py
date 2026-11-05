#!/usr/bin/env python
"""Definitive look: reconstruct local reference from MD tags, then for each
alignment-register (start,cigar,strand) signature in the tumor, print the forward-
oriented observed sequence around the candidate site (ref0 17903637, 1-based 17903638),
with BQ. Then strand-stratified, complement-corrected base counts at the site."""
import sys
from collections import defaultdict
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_3/variant_review_poc/scripts")
import bam_access

COMP = str.maketrans("ACGTacgtN", "TGCAtgcaN")
SITE_REF0 = 17903637   # 1-based 17903638
def md_mismatch_ref0s(md):
    """Given MD string, return list of ref0 positions where read mismatches ref."""
    import re
    out = []
    p = 0  # ref0 counter
    i = 0
    md = md
    # parse manually: digits = matches; letters = ref base mismatch; ^SEQ = deletion
    num = ""
    for ch in md:
        if ch.isdigit():
            num += ch
        else:
            if num:
                p += int(num); num = ""
            if ch == "^":
                out.append(("DEL", p)); num = ""
                # deletion sequence follows
                continue
            if ch.isalpha():
                out.append(("MM", p + ch.lower().find(ch)*0 + 0, p))
                p += 1
    if num:
        p += int(num)
    return out

def parse_md(md):
    """Simple correct MD parser -> ('MM', ref0) mismatches ('DEL', ref0)."""
    pos = 0
    res = []
    i = 0; n = len(md)
    while i < n:
        if md[i].isdigit():
            j = i
            while j < n and md[j].isdigit(): j += 1
            pos += int(md[i:j]); i = j
        elif md[i] == "^":
            j = i + 1
            while j < n and md[j].isalpha(): j += 1
            res.append(("DEL", pos, md[i+1:j])); pos += (j - i - 1); i = j
        else:  # mismatch letter = ref base
            res.append(("MM", pos, md[i])); i += 1; pos += 1
    return res

def run(label, opener):
    bam = opener()
    print("="*25, label, "="*25)
    regs = defaultdict(list)
    counts = {"F": defaultdict(int), "R": defaultdict(int)}
    site_examples = {}
    reads_list = []
    for col in bam.pileup("chr17", SITE_REF0, SITE_REF0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        for pr in col.pileups:
            aln = pr.alignment
            if pr.query_position is None:
                continue
            raw = aln.query_sequence[pr.query_position].upper()
            bq = aln.query_qualities[pr.query_position]
            fwd_base = raw if not aln.is_reverse else raw.translate(COMP)
            s = "F" if not aln.is_reverse else "R"
            counts[s][fwd_base] += 1
            key = (aln.reference_start, aln.cigarstring, "F" if not aln.is_reverse else "R")
            regs[key].append((fwd_base, int(bq), aln.mapping_quality, aln.query_name))
            if len(regs[key]) <= 2:
                site_examples[key] = aln
    for s in ("F", "R"):
        print(f"  strand {s}: fwd-orient bases {dict(counts[s])}")
    print("  --- registers (tumor: observed fwd-orient seq ref0-10..ref0+10 with MD) ---")
    for key, group in sorted(regs.items()):
        n = len(group)
        bases = "".join(b for b, *_ in group)
        aln = site_examples[key]
        ref_slice = aln.get_reference_sequence()  # aligned ref slice from BAM MD
        md = aln.get_tag("MD") if aln.has_tag("MD") else "none"
        mdm = parse_md(md) if md != "none" else []
        mm = [m[1] for m in mdm if m[0] == "MM"]
        print(f"  reg start={key[0]} cigar={key[1]} strand={key[2]} n={n} calls={bases}")
        print(f"      MD={md} mm_ref0={mm} mm_1based={[m+1 for m in mm]}")
        # print observed around site using forward orientation
        if not aln.is_reverse:
            obs = aln.get_forward_sequence()
            qlen = len(obs)
            # query_position for this register at the site:
            qlist = aln.get_reference_positions(full_length=True)
            # ref_slice length may differ; show obs window around the site qpos
            try:
                qpos_site = [q for q, r in enumerate(qlist) if r is not None and r + 1 == SITE_REF0 + 1][0]
            except IndexError:
                qpos_site = None
            if qpos_site is not None:
                lo, hi = max(0, qpos_site - 8), min(qlen, qpos_site + 9)
                print(f"      obs_fwd[{lo}:{hi}]={obs[lo:hi]} site_qpos={qpos_site} bq={group[0][1]}")
        else:
            print(f"      (reverse read; forward complement used)")
    bam.close()

run("tumor", bam_access.open_tumor)
run("normal", bam_access.open_normal)
