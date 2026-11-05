"""VAR0114 custom extractor: deep per-read view at chr13:80705452 C>T.

Modified copy of the shared approach (no FASTA in scope, so a consensus built
from the pileup itself serves as the reference proxy). Adds:
  - per-read mismatch positions/quals for ALT reads (vs pileup consensus)
  - reference-base NM background for REF reads
  - alt read end structure (which end, plus mates / fragment starts)
  - neighbor pileup +/-5 bp for both samples
  - local indel/clip burden in the window
"""
import sys, json, collections, bisect
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/scripts")
import pysam
from bam_access import open_tumor, open_normal

POS = 80705452  # 1-based
CHROM = "chr13"
REF, ALT = "C", "T"

out = {"variant_id": "VAR0114", "locus": f"{CHROM}:{POS} {REF}>{ALT}"}

def collect(bam):
    rec = {}
    reads = [r for r in bam.fetch(CHROM, POS - 60, POS + 60)
             if not r.is_unmapped and not r.is_secondary
             and not r.is_supplementary and not r.is_duplicate]
    rec["reads_total"] = len(reads)

    # consensus per position (reference proxy)
    pile = collections.defaultdict(collections.Counter)
    for r in reads:
        refpos = r.get_reference_positions(full_length=True)
        seq = r.query_sequence
        for qidx, rp in enumerate(refpos):
            if rp is not None:
                pile[rp][seq[qidx]] += 1
    consensus = {rp: c.most_common(1)[0][0] for rp, c in pile.items()}
    rec["consensus_at_pos"] = consensus.get(POS - 1)

    alt_reads, ref_reads, other = [], [], []
    for r in reads:
        refpos_all = r.get_reference_positions(full_length=True)
        idx = None
        for qp, rp in enumerate(refpos_all):
            if rp == POS - 1:
                idx = qp
                break
        if idx is None:
            other.append(r)
            continue
        base = r.query_sequence[idx]
        bq = r.query_qualities[idx]
        if base == ALT:
            alt_reads.append((r, idx, bq))
        elif base == REF:
            ref_reads.append((r, idx, bq))
        else:
            other.append(("base", r))
    rec["counts"] = {"alt": len(alt_reads), "ref": len(ref_reads),
                     "other_bases": [o[1].query_sequence[
                         list(o[1].get_reference_positions(full_length=True)).index(POS - 1)]
                         if isinstance(o, tuple) else "none" for o in other]}

    detail = []
    for r, idx, bq in alt_reads:
        refpos = r.get_reference_positions(full_length=True)
        seq, qual = r.query_sequence, r.query_qualities
        mm = []
        for qidx in range(len(seq)):
            rp = refpos[qidx]
            if rp is None:
                continue
            cb = consensus.get(rp)
            if cb and seq[qidx].upper() != cb.upper():
                mm.append({"pos": rp + 1, "consensus": cb, "read": seq[qidx],
                           "bq": qual[qidx],
                           "dist_to_nearest_end": min(qidx, len(seq) - 1 - qidx)})
        rec_read = {
            "name": r.query_name,
            "strand": "+" if not r.is_reverse else "-",
            "start1": r.reference_start + 1,
            "read_len": len(seq),
            "alt_offset_left": idx,
            "alt_offset_right": len(seq) - 1 - idx,
            "alt_bq": int(bq),
            "NM_tag": r.get_tag("NM") if r.has_tag("NM") else None,
            "mate_start1": (r.next_reference_start + 1) if r.next_reference_start >= 0 else None,
            "proper_pair": r.is_proper_pair,
            "tlen": r.template_length,
            "mismatches_vs_consensus": mm,
        }
        detail.append(rec_read)
    rec["alt_read_detail"] = detail

    nms = sorted(int(r.get_tag("NM")) for r, _, _ in ref_reads if r.has_tag("NM"))
    rec["ref_NM_sorted"] = nms
    rec["ref_NM_median"] = nms[len(nms)//2] if nms else None

    # neighbor pileup POS-5..POS+5 over the same read set (incl 'other')
    nb = {}
    for off in range(-5, 6):
        p = POS - 1 + off
        cnt = collections.Counter()
        for r in reads:
            refpos = r.get_reference_positions(full_length=True)
            if p in refpos:
                i = refpos.index(p)
                cnt[r.query_sequence[i] + ":" + str(int(r.query_qualities[i]))] += 1
        bases = collections.Counter()
        for k, v in cnt.items():
            bases[k.split(":")[0]] += v
        lowq = sum(v for k, v in cnt.items() if int(k.split(":")[1]) < 20)
        nb[str(off)] = {"consensus": consensus.get(p), "bases": dict(bases),
                        "lowQ_bases": lowq}
    rec["neighbors_pm5"] = nb

    loc = {"clip_total": 0, "reads_with_clip": 0, "indel_events_near": []}
    for r in reads:
        cig = r.cigartuples or []
        clip = sum(l for op, l in cig if op in (4, 5))
        if clip:
            loc["clip_total"] += clip
            loc["reads_with_clip"] += 1
        rp = r.reference_start
        for op, l in cig:
            if op in (1, 2) and abs(rp - (POS - 1)) < 30:
                loc["indel_events_near"].append({"name": r.query_name,
                                                 "type": "ins" if op == 1 else "del",
                                                 "len": l, "pos1": rp + 1})
            if op in (0, 2, 3):
                rp += l
    rec["local_indel_clip"] = loc

    # overlapping mate pairs among alt supports (double counting check)
    frags = {}
    for r, _, _ in alt_reads:
        frags.setdefault(r.query_name, []).append(r.is_reverse)
    rec["alt_read_names"] = list(frags.keys())
    rec["alt_distinct_names"] = len(frags)
    rec["alt_distinct_starts"] = len({r.reference_start for r, _, _ in alt_reads})
    rec["alt_distinct_mates"] = len({
        (r.next_reference_start, r.is_reverse) for r, _, _ in alt_reads})
    return rec

t = open_tumor(); n = open_normal()
out["tumor"] = collect(t)
out["normal"] = collect(n)

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_5/variant_review_poc/runs/VAR0114/custom_view.json", "w") as f:
    json.dump(out, f, indent=1)
print(json.dumps(out, indent=1))