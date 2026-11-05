#!/usr/bin/env python
"""Custom probe for VAR0312 (my copy, not the shared extractor).
Adds: background NM profile, per-read full mismatch maps for alt reads,
mismatch-offset family patterns, mate-read support, local ref context, and
nearby misalignment scan (window +/-150bp mismatch profile on alt vs ref reads).
Run with -I from within this directory."""
import os, sys, json, statistics as st, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
import bam_access
import pysam

CHROM, POS1 = "chr14", 81846098
POS0 = POS1 - 1
REF, ALT = "C", "T"
WIN = 150  # scan window for background mismatch profile

def cigar_mismatch_offsets(aln):
    """Return {ref_offset_from_variant: (refbase, altbase)} for mismatches vs ref,
    plus indel info, using aligned pairs restricted to the window."""
    mism = {}
    indels = []
    try:
        for qpos, rpos in aln.get_aligned_pairs(matches_only=True):
            if rpos is None or qpos is None:
                continue
            if not (POS0 - WIN <= rpos <= POS0 + WIN):
                continue
            qb = aln.query_sequence[qpos].upper()
            rb = bam_access.ref_base(CHROM, rpos) if hasattr(bam_access, "ref_base") else None
            # we don't have ref genome; use consensus-free check: rely on pileup majority later
            mism[rpos] = (qb, aln.query_qualities[qpos] if aln.query_qualities else None)
    except Exception as e:
        mism = {"err": str(e)}
    if aln.cigartuples:
        for op, l in aln.cigartuples:
            if op in (1, 2):
                indels.append((op, l, aln.reference_start))
    return mism, indels

def window_mismatch_count(aln):
    """Count mismatches vs window consensus (built after first pass). Uses global ref
    consensus dict REFCONS built in pass 1."""
    n = 0
    off_list = []
    try:
        for qpos, rpos in aln.get_aligned_pairs(matches_only=True):
            if rpos is None or qpos is None:
                continue
            if not (POS0 - WIN <= rpos <= POS0 + WIN):
                continue
            qb = aln.query_sequence[qpos].upper()
            rc = REFCONS.get(rpos)
            if rc and qb != rc:
                n += 1
                off_list.append(rpos)
    except Exception:
        pass
    return n, off_list

REFCONS = {}  # refpos -> majority base across window (pass 1)

def pass1(bam, tags):
    pile = collections.Counter()
    REFCONS.clear()
    for read in bam.fetch(CHROM, POS0 - WIN, POS0 + WIN + 1):
        if read.is_secondary or read.is_supplementary or read.is_duplicate or read.is_qcfail:
            continue
        try:
            for qpos, rpos in read.get_aligned_pairs(matches_only=True):
                if rpos is None or qpos is None:
                    continue
                if POS0 - WIN <= rpos <= POS0 + WIN:
                    pile[rpos] += 1
                    if len(REFCONS) or True:
                        REFCONS.setdefault(rpos, collections.Counter())[read.query_sequence[qpos].upper()] += 1
        except Exception:
            pass
    cons = {r: c.most_common(1)[0][0] for r, c in REFCONS.items()}
    REFCONS.clear()
    REFCONS.update(cons)
    return cons

def sample_profile(bam, name):
    cons = pass1(bam, None)
    out = {"name": name, "local_context": {POS1 + d: cons.get(POS0 + d) for d in range(-4, 5)},
           "ref_reads": [], "alt_reads": [], "other_reads": []}
    nm_all = []
    for read in bam.fetch(CHROM, POS0 - WIN, POS0 + WIN + 1):
        if read.is_secondary or read.is_supplementary or read.is_qcfail:
            continue
        if read.reference_start is None or read.reference_end is None:
            continue
        if not (read.reference_start <= POS0 < read.reference_end):
            continue
        # position on this read
        qpos = read.get_reference_positions()
        # find query index aligned at POS0 (None entry = query base not aligned)
        idx = None
        for q, r in enumerate(qpos):
            if r == POS0:
                idx = q
                break
        if idx is None:
            continue  # deletion or spanning-with-del at site
        base = read.query_sequence[idx].upper()
        bq = int(read.query_qualities[idx]) if read.query_qualities else None
        nm = read.get_tag("NM") if read.has_tag("NM") else None
        nmw, off = window_mismatch_count(read)
        rec = dict(qname=read.query_name, fwd=(not read.is_reverse), mapq=int(read.mapping_priority) if False else int(read.mapping_quality),
                   bq=bq, base_at_site=base, nm_total=int(nm) if nm is not None else None,
                   nm_window=nmw, win_mm_offsets=off, read_start=int(read.reference_start),
                   end_dist=min(idx, len(read.query_sequence) - 1 - idx),
                   dup=bool(read.is_duplicate), cigar=[(o, l) for o, l in (read.cigartuples or [])],
                   mate_start=int(read.next_reference_start), mate_rev=read.mate_is_reverse,
                   read1=read.is_read1, tlen=int(read.template_length))
        if base == REF:
            out["ref_reads"].append(rec)
        elif base == ALT:
            out["alt_reads"].append(rec)
        else:
            out["other_reads"].append(rec)
    return out

def summarize(prof):
    ref = prof["ref_reads"]; alt = prof["alt_reads"]; oth = prof["other_reads"]
    nms = [r["nm_total"] for r in ref if r["nm_total"] is not None]
    nmw = [r["nm_window"] for r in ref]
    print(f"\n== {prof['name']} ==")
    print(f"local ref context: {prof['local_context']}")
    print(f"ref n={len(ref)} other n={len(oth)} alt n={len(alt)}")
    print(f"ref NM(total): median={st.median(nms) if nms else None} mean={round(st.mean(nms),2) if nms else None} dist={collections.Counter(nms).most_common(8)}")
    print(f"ref window(±150) mismatch-count dist={collections.Counter(nmw).most_common(8)}")
    if alt:
        print("-- per ALT read --")
        for r in alt:
            print(json.dumps(r))
        # family pattern of window mismatches
        fam = collections.Counter(tuple(r["win_mm_offsets"]) for r in alt)
        print("alt window-mismatch offset families:", fam.most_common(5))
        fam0 = collections.Counter(tuple(r["win_mm_offsets"]) for r in ref)
        print("top ref window-mismatch offset families:", fam0.most_common(5))
    if oth:
        print("-- per OTHER read --")
        for r in oth:
            print(json.dumps(r))

def main():
    bt = bam_access.open_tumor()
    bn = bam_access.open_normal()
    pt = sample_profile(bt, "tumor")
    pn = sample_profile(bn, "normal")
    bt.close(); bn.close()
    summarize(pt); summarize(pn)
    # check mates of tumor alt reads: fetch mate region, find partner, base at site
    bt = bam_access.open_tumor()
    print("\n== mate check (tumor alt reads) ==")
    by_name = {}
    for read in bt.fetch(CHROM, POS0 - WIN, POS0 + WIN + 1):
        by_name.setdefault(read.query_name, []).append(read)
    for r in pt["alt_reads"]:
        parts = by_name.get(r["qname"], [])
        mate = None
        for p in parts:
            if p.query_name == r["qname"] and (p.is_read1 != r["read1"]):
                mate = p
        if mate is None:
            # mate outside window: try fetching its start
            try:
                mats = [m for m in bt.fetch(CHROM, r["mate_start"], r["mate_start"] + 300) if m.query_name == r["qname"] and (m.is_read1 != r["read1"])]
                mate = mats[0] if mats else None
            except Exception:
                mate = None
        if mate is None:
            print(f"{r['qname']}: mate not found locally (mate_start={r['mate_start']})")
            continue
        qpos = mate.get_reference_positions()
        idx = next((q for q, rr in enumerate(qpos) if rr == POS0), None)
        mb = mate.query_sequence[idx].upper() if idx is not None else "DEL/none"
        mq = int(mate.query_qualities[idx]) if (idx is not None and mate.query_qualities) else None
        print(f"{r['qname']}: mate present, fwd={not mate.is_reverse}, mapq={int(mate.mapping_quality)}, base@site={mb}, bq={mq}, dup={bool(mate.is_duplicate)}")
    bt.close()
    with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/runs/VAR0312/probe_VAR0312_out.json", "w") as fh:
        json.dump({"tumor": pt, "normal": pn}, fh, indent=2, default=str)

if __name__ == "__main__":
    main()