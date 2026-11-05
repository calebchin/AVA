import sys, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS = "chr8", 2919712
p0 = POS - 1
W = 40

def window(name, handle):
    recs = {}
    cols = {}
    for pc in handle.pileup(CHROM, p0-W, p0+W+1, min_baseq=0, min_mq=0, stepper="nofilter"):
        refpos = pc.reference_pos
        d = {}
        for pr in pc.pileups:
            a = pr.alignment
            if a.is_unmapped or a.is_secondary or a.is_supplementary or pr.is_del or pr.is_refskip:
                continue
            q = pr.query_position
            d[a.query_name] = (a.query_sequence[q], int(a.query_qualities[q]), a, name)
        cols[refpos] = d
    # pseudo-reference = majority base at each column
    pseudo = {}
    for rp, d in cols.items():
        c = collections.Counter(b for b,_,_,_ in d.values())
        pseudo[rp] = c.most_common(1)[0][0] if c else None
    # per-read mismatch profile over window
    reads = {}
    for rp, d in cols.items():
        for qn, (b, bq, a, s) in d.items():
            r = reads.setdefault(qn, {"strand": "+" if not a.is_reverse else "-", "bq_at_pos": None,
                "mapq": int(a.mapping_quality), "mismatches": [], "start": int(a.reference_start)+1,
                "read_len": len(a.query_sequence), "pos_from_start": None, "pos_from_end": None,
                "softclip_l": (a.cigartuples[0][1] if a.cigartuples and a.cigartuples[0][0]==4 else 0),
                "softclip_r": (a.cigartuples[-1][1] if a.cigartuples and a.cigartuples[-1][0]==4 else 0),
                "mate": int(a.next_reference_start)+1 if a.next_reference_start>0 else None})
            if rp == p0:
                r["bq_at_pos"] = bq
                r["base_at_pos"] = b
                r["pos_from_start"] = p0 - int(a.reference_start)
                r["read_len_eff"] = a.infer_read_length()
                r["pos_from_end"] = r.get("read_len_eff", 0) - r["pos_from_start"]
            if pseudo[rp] and b.upper() != pseudo[rp].upper():
                r["mismatches"].append({"p": rp+1, "b": b, "q": bq, "maj": pseudo[rp]})
    alt = {qn: r for qn, r in reads.items() if r.get("base_at_pos") == "T"}
    refc = sum(1 for r in reads.values() if r.get("base_at_pos") == pseudo.get(p0))
    return {"sample": name, "alt_pseudo_ref": pseudo.get(p0),
        "n_reads": len(reads), "n_ref_reads": refc, "n_alt_reads": len(alt),
        "alt_reads": alt,
        "ref_read_mm": [len(r["mismatches"]) for qn,r in reads.items() if r.get("base_at_pos")!= "T"],
        "context": {rp+1: cols[rp] if False else None for rp in range(p0-5, p0+6) if rp in cols}}

out = [window("tumor", open_tumor()), window("normal", open_normal())]
print(json.dumps(out, indent=1))
