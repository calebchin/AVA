import json, sys, time
import pysam
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access
LO, HI = -5, 5
POS0 = 17903638 - 1

def collect(bam, chrom):
    cols = {}
    for col in bam.pileup(chrom, POS0+LO, POS0+HI+1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        p = col.reference_pos
        if not (POS0+LO <= p <= POS0+HI):
            continue
        rows = []
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_duplicate or aln.is_secondary or aln.is_supplementary or aln.is_qcfail:
                continue
            qpos = pr.query_position
            base = aln.query_sequence[qpos].upper() if (qpos is not None and aln.query_sequence is not None) else None
            try: nm = int(aln.get_tag("NM"))
            except KeyError: nm = None
            qlen = aln.query_length or len(aln.query_sequence or "")
            rows.append(dict(qname=aln.query_name, base=base,
                             bq=(int(aln.query_qualities[qpos]) if qpos is not None and aln.query_qualities is not None else None),
                             is_rev=aln.is_reverse, end_dist=(min(qpos, qlen-1-qpos) if qpos is not None else None),
                             nm=nm))
        cols[p-POS0] = rows
    return cols

def consensus(cols):
    from collections import Counter
    cons = {}
    for off, rows in cols.items():
        c = Counter(r["base"] for r in rows if r["base"])
        if c:
            cons[off] = c.most_common(1)[0][0]
    return cons

for tag in ("tumor", "normal"):
    for attempt in (1,2,3):
        try:
            bam = bam_access.open_tumor() if tag=="tumor" else bam_access.open_normal()
            cols = collect(bam, "chr17"); bam.close(); break
        except Exception as e:
            print(f"{tag} attempt {attempt}: {e!r}", file=sys.stderr)
            if attempt==3: raise
            time.sleep(5)
    cons = consensus(cols)
    # per-read window mismatch count vs consensus at offsets -5,-4,0,1,2,3,4,5 (skip variant col for ref class)
    per = {}
    for off, rows in cols.items():
        c = cons.get(off)
        for r in rows:
            if r["base"] is None: continue
            d = per.setdefault(r["qname"], dict(mism=set(), alt_at0=None, bq_at0=None,
                            strand=("rev" if r["is_rev"] else "fwd"), nm=r["nm"]))
            if r["base"] != c:
                d["mism"].add(off)
            if off == 0:
                d["alt_at0"] = r["base"]; d["bq_at0"] = r["bq"]
    cons_seq = "".join(cons[o] for o in range(LO, HI+1) if o in cons)
    print(f"== {tag} consensus window: {cons_seq}")
    groups = {}
    for qn, d in per.items():
        k = d["alt_at0"]
        g = groups.setdefault(("ALT" if k=="G" else "REF" if k=="T" else "OTHER"), []).append((qn, d))
    for g, arr in groups.items():
        ms = [len(d["mism"]) for _, d in arr]
        nm = [d["nm"] for _, d in arr]
        m0 = sum(1 for _, d in arr if 0 in d["mism"])
        bq = [d["bq_at0"] for _, d in arr if d["alt_at0"] is not None]
        print(f"  {g}: n={len(arr)} win_nonconsensus (not counting col0 for non-G) mean={sum(ms)/len(ms):.2f} nm_mean={sum(x for x in nm if x is not None)/max(1,len([x for x in nm if x is not None])):.2f} contains_col0_error={m0}")
    # show alt reads' full window mismatch offsets (excluding the variant column itself)
    for qn, d in groups.get("ALT", []):
        print(f"   ALT read {qn[-6:]} strand={d['strand']} bq0={d['bq_at0']} nm={d['nm']} windowNonConsOffsets={sorted(x for x in d['mism'] if x!=0)}")
