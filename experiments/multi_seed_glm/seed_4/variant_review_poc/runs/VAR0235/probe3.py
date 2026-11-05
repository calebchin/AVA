#!/usr/bin/env python
"""VAR0235 probe #3: exact off-site mismatch site of the alt reads, and its bases."""
import json, sys, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import pysam
import bam_access

CHROM = "chr12"

def md_ref_and_read(a):
    """Return dict pos0 -> (ref_char_per_MD, read_base) using MD tag."""
    try:
        md = a.get_tag("MD")
    except KeyError:
        return {}
    a_pos = a.reference_start
    q_pos = 0  # aligned query offset within M ops
    out_map = {}
    if a.cigartuples is None:
        return {}
    ops = a.cigartuples
    ci = 0
    num = ""; i = 0
    while i < len(md):
        c = md[i]
        if c.isdigit():
            num += c; i += 1; continue
        n = int(num or "1"); num = ""
        if c in "M":
            out_map[a_pos] = (None, None); a_pos += n; q_pos += n
            for k in range(n):
                pass
        elif c in "ACGTNacgtn":
            # this is the ref char; the mismatch is at this aligned offset
            out_map[a_pos] = c
            a_pos += 1; q_pos += 1
        elif c == "N":
            out_map[a_pos] = "N"; a_pos += 1; q_pos += 1
        elif c == "^":
            i += 1
            deleted = ""
            while i < len(md) and md[i] in "ACGTNacgtn":
                deleted += md[i].upper(); i += 1
            a_pos += len(deleted)
            continue
        i_next = i
        i = i_next
        # recompute digits: the num was consumed
    return out_map

def clean_positions(a):
    """Map aligned reference position -> MD mismatch ref char (simple parser)."""
    md = a.get_tag("MD") if a.has_tag("MD") else None
    if md is None:
        return {}
    pos = a.reference_start
    mism = {}
    i = 0
    import re
    for tok in re.findall(r"[0-9]+|[ACGTNacgtn]+|\^[ACGTNacgtn]+", md):
        if tok[0].isdigit():
            pos += int(tok)
        elif tok[0] == "^":
            pos += len(tok) - 1
        else:
            for ch in tok:
                mism[pos] = ch
                pos += 1
    return mism

def base_at_aligned(a, pos0):
    cols = a.get_reference_positions(full_length=True)
    try:
        q = cols.index(pos0)
    except ValueError:
        return None
    if a.query_sequence is None:
        return None
    # full_length gives None for deletions; map to query index:
    # walk cigar aligned offset
    return None

def probe(sample, opener):
    bam = opener()
    site = collections.Counter()      # base per read at exact mismatch offsets
    per_read = []
    for a in bam.fetch(CHROM, 11467800, 11468800):
        if a.is_unmapped or a.cigartuples is None:
            continue
        # variant coverage
        cols = a.get_reference_positions(full_length=False)
        at_V = a.query_sequence[cols.index(11468314)].upper() if 11468314 in cols else None
        mism = clean_positions(a)
        for p, refc in sorted(mism.items()):
            # read base at p
            idx = None
            # map ref pos to query pos via get_reference_positions(full_length=False)
            if p in cols:
                idx = cols.index(p)
            if idx is not None:
                rb = a.query_sequence[idx].upper()
                site[(p, refc, rb)] += 1
                if abs(p - 11468314) <= 260 and at_V == "T":
                    per_read.append(dict(name=a.query_name, refpos=p, md_ref=refc, read=rb))
    return dict(mismatch_table={f"{p}/ref{r}/read{b}": n for (p, r, b), n in site.items()}, alt_read_offsite=per_read)

out = {s: probe(s, o) for s, o in (("tumor", bam_access.open_tumor),
                                   ("normal", bam_access.open_normal))}
print(json.dumps(out, indent=1, default=str))