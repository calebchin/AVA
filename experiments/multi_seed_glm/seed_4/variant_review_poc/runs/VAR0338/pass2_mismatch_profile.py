"""VAR0338 pass 2: mismatch profile of alt reads vs an empirical pileup consensus
(no embedded reference in the BAM), plus a look at which reads carry the alt on
their mate pair and local mismatch density."""
import sys, json, collections

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/scripts")
from bam_access import open_tumor  # noqa: E402

CHROM, POS0 = "chr7", 97951035 - 1
W = 150

f = open_tumor()
# build pileup consensus across [POS0-W, POS0+W]
counts = collections.defaultdict(collections.Counter)
for read in f.fetch(CHROM, POS0 - W, POS0 + W):
    if read.is_unmapped or read.is_secondary or read.is_supplementary:
        continue
    qpos = 0
    rpos = read.reference_start
    for op, ln in (read.cigartuples or []):
        if op in (0, 7, 8):
            for i in range(ln):
                counts[rpos + i][read.query_sequence[qpos + i].upper()] += 1
            qpos += ln
            rpos += ln
        elif op == 1:
            qpos += ln
        elif op == 2:
            rpos += ln
        elif op == 4:
            qpos += ln

consensus = {p: c.most_common(1)[0][0] for p, c in counts.items() if len(c)}
print("site consensus base:", consensus.get(POS0))

out = []
for read in f.fetch(CHROM, POS0 - W, POS0 + W):
    if read.is_unmapped or read.is_secondary or read.is_supplementary:
        continue
    if read.reference_start > POS0 or read.reference_end <= POS0:
        continue
    base = None
    qpos = 0
    rpos = read.reference_start
    for op, ln in (read.cigartuples or []):
        if op in (0, 7, 8):
            if rpos <= POS0 < rpos + ln:
                base = read.query_sequence[qpos + (POS0 - rpos)].upper()
            qpos += ln
            rpos += ln
        elif op == 1:
            qpos += ln
        elif op == 2:
            rpos += ln
        elif op == 4:
            qpos += ln
    if not base:
        continue
    is_alt = base == "C"
    # mismatch profile
    mism = collections.Counter()
    details = []
    qpos = 0
    rpos = read.reference_start
    for op, ln in (read.cigartuples or []):
        if op in (0, 7, 8):
            for i in range(ln):
                c = consensus.get(rpos + i)
                if c and read.query_sequence[qpos + i].upper() != c:
                    mism[read.query_sequence[qpos + i].upper() + ">" + c] += 1
                    details.append((rpos + i - POS0, read.query_sequence[qpos + i].upper(), c))
            qpos += ln
            rpos += ln
        elif op == 1:
            details.append(("ins", ln))
        elif op == 2:
            details.append(("del", ln, rpos - POS0))
            rpos += ln
        elif op == 4:
            qpos += ln
    n_cons = sum(1 for p in range(read.reference_start, read.reference_end) if p in consensus)
    out.append({
        "qname": read.query_name,
        "alt": is_alt,
        "mapq": read.mapping_quality,
        "start": read.reference_start + 1,
        "end": read.reference_end,
        "read_len": read.infer_read_length(),
        "nm": read.get_tag("NM") if read.has_tag("NM") else None,
        "mismatch_vs_consensus": sum(mism.values()),
        "consensus_len_covered": n_cons,
        "mm_types": dict(mism),
        "mm_detail": details,
        "mate_start_field": read.next_reference_start + 1,
    })
    if is_alt:
        print(json.dumps(out[-1]))

alts = [r for r in out if r["alt"]]
refs = [r for r in out if not r["alt"]]
mm_alt = [r["mismatch_vs_consensus"] for r in alts]
mm_ref = [r["mismatch_vs_consensus"] for r in refs]
mm_ref.sort()
import statistics
print("alt mm:", mm_alt, "ref mm median:", statistics.median(mm_ref),
      "mean:", round(statistics.mean(mm_ref), 2), "n_ref:", len(mm_ref))
print("overlapping_reads_total:", len(out))

# do alt reads' mates also cover the region / support alt?
for r in alts:
    print("alt read", r["qname"], "mate at", r["mate_start_field"])
f.close()
with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_4/variant_review_poc/runs/VAR0338/custom_evidence2.json", "w") as fh:
    json.dump(out, fh, indent=2)