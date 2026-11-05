"""Custom read-level checks for VAR0325 chr18:136334 G>A (GRCh38).

Checks added beyond the shared extractor:
  1. Neighbor-base context (+/-1..5) in tumor and normal.
  2. Per-read mismatch positions on tumor reads vs a normal-derived reference proxy.
  3. Indel proximity (+/-10 bp) on covering reads.
  4. Mate placement (distinct mates vs reads; discordant mates).
  5. Depth profile +/-20 bp (ref dropout check).
Transient network/BGZF errors are retried with fresh handles.
Run with -I; alignment files accessed only via bam_access.
"""
import sys, json, collections

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts")
from bam_access import open_tumor, open_normal

CHROM, POS, REF, ALT = "chr18", 136334, "G", "A"
ZERO = POS - 1
LO, HI = ZERO - 300, ZERO + 300

out = {"locus": f"{CHROM}:{POS} {REF}>{ALT}", "checks": {}}


def with_fresh(opener, fn, *args, **kwargs):
    """Open a fresh handle, run fn(fh, *args), retry transient errors."""
    last = None
    for attempt in range(6):
        fh = None
        try:
            fh = opener()
            return fn(fh, *args, **kwargs)
        except Exception as e:
            last = e
            print(f"[retry {attempt} {getattr(fn, '__name__', fn)}] {e}")
        finally:
            try:
                if fh is not None:
                    fh.close()
            except Exception as e:
                print(f"[close failed] {e}")
    raise last


def consensus_at(fh):
    """Majority base at each reference position in [LO,HI)."""
    cons = {}
    for pileupcol in fh.pileup(CHROM, LO, HI, truncate=False, stepper="nofilter",
                               min_baseq=0, min_mq=0):
        p = pileupcol.reference_pos
        if not (LO <= p < HI):
            continue
        counts = collections.Counter()
        for r in pileupcol.pileups:
            if r.is_refskip or r.is_del:
                counts["-"] += 1
            else:
                counts[r.alignment.seq[r.query_position].upper()] += 1
        if counts:
            cons[p] = counts.most_common(1)[0][0]
    return cons


def context_pm5(fh, key):
    ctx = {}
    counts_all = collections.defaultdict(collections.Counter)
    for pileupcol in fh.pileup(CHROM, ZERO - 5, ZERO + 6, truncate=True,
                               stepper="nofilter", min_baseq=0, min_mq=0):
        p = pileupcol.reference_pos
        if ZERO - 5 <= p < ZERO + 6:
            for r in pileupcol.pileups:
                if r.is_refskip or r.is_del:
                    counts_all[p]["-"] += 1
                else:
                    counts_all[p][r.alignment.seq[r.query_position].upper()] += 1
    for offset in range(-5, 6):
        ctx[offset] = dict(counts_all[ZERO + offset])
    out["checks"].setdefault(key, {})["context_pm5"] = ctx


def depth_profile(fh, key):
    prof = {p + 1: 0 for p in range(ZERO - 20, ZERO + 21)}
    for pileupcol in fh.pileup(CHROM, ZERO - 20, ZERO + 21, truncate=True,
                               stepper="nofilter", min_baseq=0, min_mq=0):
        prof[pileupcol.reference_pos + 1] = len(pileupcol.pileups)
    out["checks"].setdefault(key, {})["depth_profile_pm20"] = prof


def read_detail(fh, key, refproxy):
    reads = []
    mismatch_pos_hist = collections.Counter()
    for aln in fh.fetch(CHROM, ZERO, ZERO + 1):
        if aln.is_unmapped or aln.is_secondary or aln.is_supplementary or aln.is_duplicate:
            continue
        seq = aln.query_sequence
        quals = aln.query_qualities
        if seq is None:
            continue
        qpos_at_ref = {}
        rpos, qpos = aln.reference_start, 0
        indels_near = 0
        for op, length in (aln.cigartuples or []):
            if op in (0, 7, 8):
                for k in range(length):
                    qpos_at_ref[rpos + k] = qpos + k
                rpos += length
                qpos += length
            elif op == 1:
                if abs(rpos - ZERO) <= 10:
                    indels_near += 1
                qpos += length
            elif op == 4:
                qpos += length
            elif op in (2, 3):
                if abs(rpos - ZERO) <= 10:
                    indels_near += 1
                rpos += length
        qp = qpos_at_ref.get(ZERO)
        if qp is None:
            continue
        mismatches = []
        for rp, q2 in qpos_at_ref.items():
            rb = refproxy.get(rp)
            if rb and rb != "-" and seq[q2].upper() != rb:
                mismatches.append((rp - POS, seq[q2].upper(), rb,
                                   int(quals[q2]) if quals is not None else -1))
        for m in mismatches:
            mismatch_pos_hist[m[0]] += 1
        reads.append({
            "base": seq[qp].upper(),
            "bq": int(quals[qp]) if quals is not None else -1,
            "mapq": aln.mapping_quality,
            "strand": "-" if aln.is_reverse else "+",
            "start": aln.reference_start + 1,
            "len": aln.query_length,
            "indels_within_10bp": indels_near,
            "n_mismatch_vs_proxy": len(mismatches),
            "near_mismatch_15bp": [m for m in mismatches if abs(m[0]) <= 15],
            "mate_chr": aln.next_reference_name,
            "mate_start": aln.next_reference_start + 1,
        })
    c = out["checks"].setdefault(key, {})
    c["n_reads"] = len(reads)
    c["base_counts"] = dict(collections.Counter(r["base"] for r in reads))
    if reads:
        mm = sorted(r["n_mismatch_vs_proxy"] for r in reads)
        c["mismatch_vs_proxy_median"] = mm[len(mm) // 2]
        c["mismatch_vs_proxy_mean"] = round(sum(mm) / len(mm), 2)
        c["mismatch_vs_proxy_max"] = mm[-1]
        reads_with_alt_extra_mm = [r for r in reads
                                   if r["base"] == ALT and r["n_mismatch_vs_proxy"] > 1]
        c["alt_reads_with_extra_mismatch"] = len(reads_with_alt_extra_mm)
    c["reads_with_indel_within_10bp"] = sum(1 for r in reads if r["indels_within_10bp"] > 0)
    c["per_read"] = reads
    return reads


# ---- run ----
nproxy = with_fresh(open_normal, consensus_at)
out["checks"]["normal_consensus_at_pos"] = nproxy.get(ZERO)
out["checks"]["proxy_consensus_len"] = len(nproxy)

with_fresh(open_tumor, context_pm5, "tumor")
with_fresh(open_normal, context_pm5, "normal")
with_fresh(open_tumor, read_detail, "tumor_reads", nproxy)
with_fresh(open_normal, read_detail, "normal_reads", nproxy)
with_fresh(open_tumor, depth_profile, "tumor")
with_fresh(open_normal, depth_profile, "normal")

with open("/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/runs/VAR0325/custom_checks.json", "w") as f:
    json.dump(out, f, indent=1)

# ---- console summary ----
for s in ("tumor", "normal"):
    c = out["checks"][s]
    print(f"--- {s} context +/-5:",
          {k: v for k, v in sorted(c["context_pm5"].items(), key=lambda kv: int(kv[0]))})
print("normal consensus at POS:", out["checks"]["normal_consensus_at_pos"],
      "(proxy positions:", out["checks"]["proxy_consensus_len"], ")")
t = out["checks"]["tumor_reads"]
n = out["checks"]["normal_reads"]
print("tumor bases:", t["base_counts"],
      "| mismatch_vs_proxy med/mean/max:",
      t.get("mismatch_vs_proxy_median"), t.get("mismatch_vs_proxy_mean"),
      t.get("mismatch_vs_proxy_max"),
      "| alt reads with >1 extra mismatch:", t.get("alt_reads_with_extra_mismatch"))
print("normal bases:", n["base_counts"],
      "| mismatch_vs_proxy med/mean/max:",
      n.get("mismatch_vs_proxy_median"), n.get("mismatch_vs_proxy_mean"),
      n.get("mismatch_vs_proxy_max"))
print("reads with indel <=10bp — tumor:", t["reads_with_indel_within_10bp"],
      "normal:", n["reads_with_indel_within_10bp"])
print("tumor depth +/-20:", list(out["checks"]["tumor"]["depth_profile_pm20"].values()))
print("normal depth +/-20:", list(out["checks"]["normal"]["depth_profile_pm20"].values()))
mmpos = collections.Counter()
for r in t["per_read"]:
    for m in r["near_mismatch_15bp"]:
        mmpos[m[0]] += 1
print("tumor mismatch positions +/-15bp of POS:", dict(sorted(mmpos.items())))
mates = set((r["mate_chr"], r["mate_start"]) for r in t["per_read"])
print("tumor distinct mates:", len(mates), "for", len(t["per_read"]), "reads")
starts = collections.Counter(r["start"] for r in t["per_read"])
print("tumor start multiplicity (max):", max(starts.values()), "distinct starts:", len(starts))
print("sample tumor read:", t["per_read"][0])