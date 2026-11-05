#!/usr/bin/env python
"""Pass 4: lane/tile/read-group composition of reads covering the locus;
T-run upstream extent (585-610 consensus); strand-specific mismatch rate at
the LEFT run boundary; qlen x lane cross-tab for fwd reads at 606."""
import sys, json
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import bam_access

POS0 = 105598605

for tag, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
    bam = opener()
    hdr = bam.header
    rgs = hdr.to_dict().get("RG", [])
    print(f"===== {tag} read groups: {rgs}")
    rows = []
    # upstream consensus 585-605
    up = {}
    for aln in bam.fetch("chr7", 105598584, 105598605):
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
            continue
        seq = aln.query_sequence
        if not seq:
            continue
        ref_pos = aln.reference_start
        qi = 0
        for op, l in (aln.cigartuples or []):
            if op == 5:
                continue
            if op == 4:
                qi += l
            elif op in (2, 3):
                ref_pos += l
            elif op in (0, 7, 8):
                for k in range(l):
                    p = ref_pos + k
                    if 105598584 <= p < 105598605:
                        up.setdefault(p, {}).setdefault(seq[qi + k].upper(), 0)
                        up[p][seq[qi + k].upper()] += 1
                ref_pos += l
                qi += l
            elif op == 1:
                qi += l
    print("upstream consensus 1-based 105598585..105598605:")
    s = ""
    for p in range(105598584, 105598605):
        c = up.get(p, {})
        best = max(c.items(), key=lambda kv: kv[1]) if c else ("N", 0)
        s += best[0]
    print("  " + s + "  (last char = 105598605 = run's right neighbor? no: run 596-605 = T)")
    for p in range(105598584, 105598605):
        c = up.get(p, {})
        tot = sum(c.values())
        second = sorted(c.items(), key=lambda kv: -kv[1])[1:2] if len(c) > 1 else []
        print(f"   {p+1}: {dict(sorted(c.items()))} depth={tot}")

    # reads covering 606 with lane/tile
    for aln in bam.fetch("chr7", POS0, POS0 + 1):
        if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
            continue
        seq = aln.query_sequence
        if aln.query_sequence is None:
            continue
        ref_pos = aln.reference_start
        qi = 0
        qp = None
        for op, l in (aln.cigartuples or []):
            if op == 5:
                continue
            if op == 4:
                qi += l
            elif op in (2, 3):
                ref_pos += l
            elif op in (0, 7, 8):
                if ref_pos <= POS0 < ref_pos + l:
                    qp = qi + (POS0 - ref_pos)
                ref_pos += l
                qi += l
            elif op == 1:
                qi += l
            else:
                ref_pos += l
        if qp is None:
            continue
        parts = aln.query_name.split(":")
        rg = aln.get_tag("RG") if aln.has_tag("RG") else None
        rows.append(dict(base=seq[qp].upper(),
                         bq=int(aln.query_qualities[qp]) if aln.query_qualities is not None else None,
                         rev=aln.is_reverse, mapq=aln.mapping_quality,
                         inst=parts[0], run=parts[1], flowcell=parts[2], lane=parts[3], tile=parts[4],
                         qlen=aln.query_length, rg=rg, qpos=qp))
    bam.close()
    from collections import Counter
    print("base x lane x qlen-bin (fwd reads @606):")
    for r in sorted(rows, key=lambda r: (r["lane"], r["qlen"] > 65, r["base"])):
        if not r["rev"]:
            print(f"  {r['base']} bq={r['bq']:<3} lane={r['lane']} tile={r['tile']} qlen={r['qlen']} rg={r['rg']} mpq={r['mapq']}")
    print("alt-read lane/tile/rg:", [(r["lane"], r["tile"], r["rg"], r["qlen"]) for r in rows if r["base"] == "T"])
    longq = Counter((r["lane"], "long" if r["qlen"] > 65 else "short", r["base"]) for r in rows if not r["rev"])
    print("fwd long/short breakdown:", dict(longq))
    allq = Counter(("rev" if r["rev"] else "fwd", r["base"]) for r in rows)
    print("strand x base:", dict(allq))