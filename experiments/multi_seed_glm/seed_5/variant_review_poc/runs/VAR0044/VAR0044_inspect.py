"""Custom read-level inspection for VAR0044 (chr22:30118352 A>G).
Uses the shared read-only bam_access helper. Writes nothing outside this dir.
Adds:
  - CIGAR indel context within +/-10bp of the site for all overlapping reads
  - per-position pileup base composition in a +/-40bp window (to spot nearby
    recurrent mismatches / indel clusters that could drive misalignment)
  - alt-read detail: fragment start, mate info, end distance, position of the
    variant base within the read, sequence context around the site
"""
import sys, os, json, collections
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import pysam
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr22", 30118352, "A", "G"
P0 = POS - 1  # 0-based

def pileup_window(bam, name):
    col = bam.pileup(CHROM, P0 - 40, P0 + 41, truncate=True, stepper="nofilter",
                     min_base_quality=0, max_depth=10000)
    rows = []
    for c in col:
        rpos = c.reference_pos
        if P0 - 40 <= rpos <= P0 + 40:
            cnt = collections.Counter()
            indel = 0
            for pr in c.pileups:
                if pr.is_refskip:
                    cnt["*"] += 1
                    continue
                if pr.is_del:
                    cnt["-"] += 1
                    continue
                if pr.alignment is None or pr.query_position is None:
                    continue
                cnt[pr.alignment.query_sequence[pr.query_position]] += 1
                ind = pr.indel
                if ind:
                    indel += 1
            rows.append({"pos1": rpos + 1,
                         "counts": {k: v for k, v in cnt.items() if v},
                         "reads_with_indel_at_anchor": indel})
    return rows

def read_detail(bam, name):
    out = {"alt": [], "cigars_indel_near": []}
    for r in bam.fetch(CHROM, P0, P0 + 1):
        if r.is_unmapped or r.is_secondary or r.is_supplementary:
            continue
        seq = r.query_sequence
        if seq is None or r.reference_start is None:
            continue
        # find variant position within read via aligned pairs
        qpos = None
        for qp, rp in r.get_aligned_pairs(matches_only=False, with_seq=False):
            if rp == P0:
                qpos = qp
                break
        base = seq[qpos] if (qpos is not None and qpos < len(seq)) else None
        cigar = r.cigarstring
        # any indel within 10bp of the site (in reference coords)?
        has_near_indel = False
        rp = r.reference_start
        for op, ln in r.cigartuples or []:
            if op in (1, 2, 4) and P0 - 10 <= rp <= P0 + 10:
                has_near_indel = True
            if op != 4:
                rp += ln if op in (0, 2, 3, 7, 8) or op == 2 else 0
                if op in (0, 7, 8, 2, 3):
                    rp += 0  # already added
        rp2 = r.reference_start
        for op, ln in r.cigartuples or []:
            if op in (2, 3) and abs(rp2 + ln / 2 - P0) <= 10:
                has_near_indel = True
            if op in (1, 4):
                rp2 += 0
            elif op in (2, 3):
                rp2 += ln
                if abs(rp2 - P0) <= 10:
                    has_near_indel = True
            else:
                rp2 += ln
        if has_near_indel:
            out["cigars_indel_near"].append({"qname": r.query_name, "cigar": cigar,
                                             "start1": r.reference_start + 1,
                                             "base_at_site": base})
        if base == ALT:
            end_dist = None
            if r.cigartuples and r.cigartuples[-1][0] == 4:
                last = r.infer_read_end() if False else None
            # distance from variant base to nearest read end (query coords)
            if qpos is not None:
                end_dist = min(qpos, len(seq) - 1 - qpos)
            out["alt"].append({
                "qname": r.query_name,
                "flag": r.flag,
                "strand": "-" if r.is_reverse else "+",
                "start1": r.reference_start + 1,
                "end1": r.reference_end,
                "mate_start1": (r.next_reference_start + 1) if r.next_reference_id >= 0 else None,
                "is_dup": bool(r.is_duplicate),
                "bq_at_site": (r.query_qualities[qpos] if qpos is not None and r.query_qualities else None),
                "mapq": r.mapping_quality,
                "cigar": cigar,
                "query_pos_0based": qpos,
                "read_len": len(seq),
                "end_dist": end_dist,
                "context": (seq[max(0, qpos - 5):qpos + 6] if qpos is not None else None),
                "NM": (r.get_tag("NM") if r.has_tag("NM") else None),
            })
    return out

result = {}
for nm, opener in (("tumor", open_tumor), ("normal", open_normal)):
    b = opener()
    result[nm] = {
        "window": pileup_window(b, nm),
        "reads": read_detail(b, nm),
    }
    b.close()

with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "context_check.json"), "w") as f:
    json.dump(result, f, indent=1)

# concise human summary
for nm in ("tumor", "normal"):
    d = result[nm]
    print("====", nm)
    for row in d["window"]:
        c = row["counts"]
        tot = sum(c.values())
        nonmaj = {k: v for k, v in c.items() if v < 0.9 * tot and k not in (max(c, key=c.get),)}
        flag = " <-- nonRef frac" if (tot and nonmaj and max(c.values()) / tot < 0.95) else ""
        base = max(c, key=c.get) if c else "?"
        print(f"{row['pos1']:>9} {base}({tot}) indelAnchors={row['reads_with_indel_at_anchor']}{flag} {c if base==REF else ''}")
    for r in d["reads"]["alt"]:
        print("ALT", r["strand"], "start", r["start1"], "end", r["end1"], "mate", r["mate_start1"],
              "dup", r["is_dup"], "bq", r["bq_at_site"], "mq", r["mapq"], "NM", r["NM"],
              "end_dist", r["end_dist"], "ctx", r["context"], "cig", r["cigar"])
    print("near-indel cigars:", len(d["reads"]["cigars_indel_near"]))