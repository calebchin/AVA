#!/usr/bin/env python
"""Extra read-level views for VAR0008 chr5:132982237 A>G (derived from my copy).

Adds: (1) per-read detail incl. MD-tag mismatch list for alt reads so we can see
whether the alt base sits in a local error cluster; (2) mate overlap check;
(3) +/- window pileup of non-reference bases per strand; (4) fragment/QNAME info.
Evidence only -- no verdict.
"""
import json, os, sys, statistics as st
import pysam
S = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts"
if S not in sys.path:
    sys.path.insert(0, S)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import bam_access

CHROM, POS1, REF, ALT = "chr5", 132982237, "A", "G"
POS0 = POS1 - 1
WIN = 30  # bp of context on each side for mismatch scan


def detail(bam, label, out):
    pos0 = POS0
    rows = []
    # --- all reads spanning the site, incl. mate & MD info ---
    for col in bam.pileup(CHROM, pos0, pos0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != pos0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            base = aln.query_sequence[qpos].upper() if (qpos is not None and aln.query_sequence) else None
            bq = int(aln.query_qualities[qpos]) if (qpos is not None and aln.query_qualities is not None) else None
            try:
                md = aln.get_tag("MD")
            except KeyError:
                md = None
            rows.append(dict(
                qname=aln.query_name, flag=aln.flag, is_rev=aln.is_reverse,
                read1=aln.is_read1, read2=aln.is_read2,
                start=int(aln.reference_start) + 1, end=int(aln.reference_end),
                cigar=aln.cigarstring, mapq=int(aln.mapping_quality),
                base=base, bq=bq, qpos=qpos, qlen=aln.query_length,
                nm=(int(aln.get_tag("NM")) if aln.has_tag("NM") else None),
                md=md, mate_start=int(aln.next_reference_start) + 1,
                mate_rev=aln.mate_is_reverse, proper=aln.is_proper_pair,
                dup=aln.is_duplicate, sec=aln.is_secondary, supp=aln.is_supplementary))
    alt_rows = [r for r in rows if r["base"] == ALT and not (r["dup"] or r["sec"] or r["supp"])]
    ref_rows = [r for r in rows if r["base"] == REF and not (r["dup"] or r["sec"] or r["supp"])]

    # --- for each alt read, list all mismatches to reference (left-aligned, unclipped)
    # within +/- WIN bp of the site by walking MD tag
    def md_mismatches(r):
        out_mm = []
        if not r["md"]:
            return out_mm
        pos = r["start"]; i = 0; md = r["md"]; num = ""
        while i < len(md):
            c = md[i]
            if c.isdigit():
                num += c; i += 1; continue
            if c == "^":  # deletion of following bases
                j = i + 1; delseq = ""
                while j < len(md) and md[j].isalpha():
                    delseq += md[j]; j += 1
                out_mm.append(dict(kind="del", ref_pos=pos, seq=delseq))
                pos += len(delseq); i = j; num = ""; continue
            # mismatch letter(s)
            j = i
            while j < len(md) and md[j].isalpha() and md[j] != "^":
                j += 1
            for k in range(i, j):
                out_mm.append(dict(kind="mm", ref_pos=pos, alt_base=md[k].upper()))
                pos += 1
            i = j; num = ""
            # consume digits next loop
        # re-walk to pair with numbers properly
        out_mm = []; pos = r["start"]; i = 0
        while i < len(md):
            c = md[i]
            if c.isdigit():
                num = ""
                while i < len(md) and md[i].isdigit():
                    num += md[i]; i += 1
                pos += int(num); continue
            if c == "^":
                j = i + 1; delseq = ""
                while j < len(md) and md[j].isalpha():
                    delseq += md[j]; j += 1
                out_mm.append(dict(kind="del", ref_pos=pos, seq=delseq))
                pos += len(delseq); i = j; continue
            out_mm.append(dict(kind="mm", ref_pos=pos, alt_base=c.upper())); pos += 1; i += 1
        return out_mm

    for r in alt_rows + ref_rows:
        mms = [m for m in md_mismatches(r)
               if m["kind"] == "mm" and abs(m["ref_pos"] - POS1) <= WIN]
        mms = [m for m in mms if not (m["ref_pos"] == POS1)]
        ins = [m for m in md_mismatches(r) if m["kind"] == "del" and abs(m["ref_pos"] - POS1) <= WIN]
        r["near_mismatches"] = mms
        r["near_dels"] = ins

    # --- window pileup: non-ref bases per strand per position (+/- win bp)
    win_pile = {}
    for col in bam.pileup(CHROM, pos0 - WIN, pos0 + WIN, truncate=False, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        p = col.reference_pos
        cnt = {"n": 0}
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_duplicate or aln.is_secondary or aln.is_supplementary:
                continue
            if pr.query_position is None or not aln.query_sequence:
                continue
            b = aln.query_sequence[pr.query_position].upper()
            if b in ("A", "C", "G", "T"):
                cnt["n"] += 1
                cnt[f"{b}_{'R' if aln.is_reverse else 'F'}"] = cnt.get(f"{b}_{'R' if aln.is_reverse else 'F'}", 0) + 1
        if cnt["n"] >= 5:
            win_pile[str(p + 1)] = cnt

    qs = sorted({r["qname"] for r in alt_rows})
    qnames_ref = [r["qname"] for r in ref_rows]
    out[f"{label}_summary"] = dict(
        span_rows=len(rows), alt_qnames=qs, alt_n=len(alt_rows), ref_n=len(ref_rows),
        alt_qname_detail=[r for r in alt_rows],
        alt_near_mismatch_only=[dict(qname=r["qname"], start=r["start"], strand="-" if r["is_rev"] else "+",
                                     bq=r["bq"], qpos=r["qpos"], qlen=r["qlen"], nm=r["nm"],
                                     md=r["md"], near=r["near_mismatches"], dels=r["near_dels"]) for r in alt_rows],
        window_pile=win_pile,
        ref_dups=0)
    return out


res = {}
bt = bam_access.open_tumor(); detail(bt, "tumor", res); bt.close()
bn = bam_access.open_normal(); detail(bn, "normal", res); bn.close()
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0008/deep_view.json", "w") as fh:
    json.dump(res, fh, indent=1)

for lab in ("tumor", "normal"):
    print(f"== {lab} ==")
    for d in res[f"{lab}_summary"]["alt_qname_detail"]:
        print(" ALT", d["qname"], "start", d["start"], "end", d["end"], "strand", "-" if d["is_rev"] else "+",
              "r1/r2", int(d["read1"]), int(d["read2"]), "bq", d["bq"], "qpos", d["qpos"], "/", d["qlen"],
              "mapq", d["mapq"], "nm", d["nm"], "md", d["md"], "mate", d["mate_start"],
              "mate_rev", int(d["mate_rev"]), "proper", int(d["proper"]))
    print(" near-mm per alt read:")
    for d in res[f"{lab}_summary"]["alt_near_mismatch_only"]:
        print("   ", d["qname"], "near=",
              [(m["ref_pos"], m.get("alt_base") or m.get("seq")) for m in d["near"]],
              "dels=", [x['ref_pos'] for x in d["dels"]])
    wp = res[f"{lab}_summary"]["window_pile"]
    print(f" window pileup +/-30bp around {POS1} (non-ref bases per strand):")
    for p in sorted(wp, key=int):
        c = wp[p]
        nonref = {k: v for k, v in c.items() if k != "n" and (k.startswith("G_") or k.startswith("A_") or k.startswith("C_") or k.startswith("T_"))}
        if p == str(POS1) or nonref:
            print(f"   pos {p}: depth {c['n']}", nonref)