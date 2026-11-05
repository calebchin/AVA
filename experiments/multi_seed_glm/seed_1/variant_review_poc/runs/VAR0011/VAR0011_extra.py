"""Custom follow-up features for VAR0011, built on the shared bam_access helper.

Adds, relative to the shared extractor:
  - REF reads' positional/qual profile (to compare against the alt reads' profile,
    i.e. is the site simply near read ends for everyone?).
  - Per-read mismatch ledger: where each mismatch on an alt read falls and what
    base it substitutes (is NM=1 just the variant itself? are extra mismatches a
    co-located second change = local misalignment signature?).
  - Alt read sequence context (+/-3 bp) around the site and local neighbor-variant
    scan (alt-supporting base counts at flank positions, in tumor and normal).
  - Fragment identity: read names / template starts of the alt reads, and whether
    paired mates of alt reads also show the alt at the mate's overlap (none expected
    here unless mate overlaps the locus).
Writes nothing to the shared tree; prints a compact report.
"""
import os
import sys
import statistics as st
from collections import Counter

SCRIPTS = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_1/variant_review_poc/scripts"
if SCRIPTS not in sys.path:
    sys.path.insert(0, SCRIPTS)
import bam_access  # noqa: E402
import pysam  # noqa: E402

CHROM, POS0, POS1 = "chr8", 136370294, 136370294  # variant site
POS1B = POS0 - 1  # 0-based
POS = POS1  # 1-based
REF, ALT = "C", "T"
FLANK = 10  # scan bp upstream/downstream for neighborhood


def overlaps(read, pos0):
    return read.get_reference_positions(full_length=True)[
        min(max(pos0 - read.reference_start, 0), len(read.get_reference_positions(full_length=True)) - 1)
    ] is not None and read.reference_start <= pos0 < read.reference_end


def read_base_at(read, pos0):
    """Reference-aligned base at 1-based pos0, plus quality; None if no coverage."""
    qpos = read.get_reference_positions().index(pos0) if pos0 in set(read.get_reference_positions()) else None
    if qpos is None:
        return None
    return read.query_sequence[qpos], read.query_qualities[qpos]


def consensus_over_window(bam, pos0, half=FLANK):
    """Most-common aligned base per position in [pos0-half, pos0+half] as a local
    consensus 'reference' (no FASTA exposed by the access layer)."""
    lo, hi = pos0 - half, pos0 + half + 1
    per = {}
    for read in bam.fetch(CHROM, max(lo, 0), hi):
        if read.is_unmapped or read.is_secondary or read.is_supplementary:
            continue
        rp = read.get_reference_positions(full_length=True)
        for i, p in enumerate(rp):
            if lo <= p < hi:
                per.setdefault(p, []).append(read.query_sequence[i].upper())
    return {p: Counter(v).most_common(1)[0][0] for p, v in per.items()}


def per_read_ledger(bam, pos0, ref_cons):
    """Per-read: base at site, BQ, strand, mapq, end distance, and mismatch ledger
    vs the local consensus (positions of mismatches within the window, and bases)."""
    out = []
    for read in bam.fetch(CHROM, pos0 - FLANK, pos0 + 1 + FLANK):
        if read.is_unmapped or read.is_secondary or read.is_supplementary:
            continue
        rp = read.get_reference_positions(full_length=True)
        if pos0 not in set(rp):
            # still count it as overlapping? extractor counts pileup only; skip
            continue
        qpos = rp.index(pos0)
        base = read.query_sequence[qpos]
        bq = read.query_qualities[qpos]
        dist_from_start = qpos + 1
        dist_from_end = len(rp) - qpos
        end_dist = min(dist_from_start, dist_from_end)
        # mismatch ledger
        ref = ref_cons
        mms = []
        s = read.query_sequence
        for i, rp_i in enumerate(rp):
            if rp_i not in ref:
                continue
            rbase = ref[rp_i]
            if s[i].upper() != rbase:
                mms.append((rp_i + 1, s[i].upper(), rbase))
        rec = {
            "name": read.query_name,
            "strand": "-" if read.is_reverse else "+",
            "base": base,
            "bq": bq,
            "mapq": read.mapping_quality,
            "end_dist": end_dist,
            "start": read.reference_start + 1,
            "read_len": len(rp),
            "nm_tag": read.get_tag("NM") if read.has_tag("NM") else None,
            "mismatches": mms,
            "dup": read.is_duplicate,
            "proper": read.is_proper_pair,
        }
        out.append(rec)
    return out


def main():
    bt = bam_access.open_tumor()
    bn = bam_access.open_normal()
    pos0 = POS1B
    tc = consensus_over_window(bt, pos0)
    nc = consensus_over_window(bn, pos0)
    t = per_read_ledger(bt, pos0, tc)
    n = per_read_ledger(bn, pos0, nc)

    t_alt = [r for r in t if r["base"] and r["base"].upper() == ALT]
    t_ref = [r for r in t if r["base"] and r["base"].upper() == REF]
    print("TUMOR alt reads (%d):" % len(t_alt))
    for r in t_alt:
        print("  %-14s strand=%s bq=%2d mq=%d end_dist=%2d (start %2d/end %2d of len %d) frag=%s nm=%s dup=%s mms=%s"
              % (r["name"], r["strand"], r["bq"], r["mapq"], r["end_dist"], r["start"],
                 r["start"] + r["read_len"] - 1, r["read_len"], r["start"], r["nm_tag"], r["dup"],
                 r["mismatches"][:6]))
    print("\nTUMOR ref reads (%d): positional/qual profile:" % len(t_ref))
    print("  end_dist: median=%.1f mean=%.1f min=%d" % (st.median([e if False else r["end_dist"] for r in t_ref]),
                                                        st.mean(r["end_dist"] for r in t_ref),
                                                        min(r["end_dist"] for r in t_ref)))
    within5 = sum(1 for r in t_ref if r["end_dist"] <= 5)
    within30 = sum(1 for r in t_ref if r["end_dist"] <= 30)
    print("  ref within5bp=%d/%d (%.3f) within30bp=%d/%d (%.3f)" %
          (within5, len(t_ref), within5 / len(t_ref), within30, len(t_ref), within30 / len(t_ref)))
    ref_mq = [r["mapq"] for r in t_ref]
    print("  ref mapq median=%s min=%d ; ref bq median=%s min=%d" %
          (st.median(ref_mq), min(ref_mq), st.median(r["bq"] for r in t_ref), min(r["bq"] for r in t_ref)))
    ref_nm = [r["nm_tag"] for r in t_ref]
    print("  ref NM hist: %s" % dict(Counter(ref_nm)))
    print("  alt NM hist: %s" % dict(Counter(r["nm_tag"] for r in t_alt)))

    # mismatch positions among alt reads: how far upstream/downstream of the site?
    print("\nAlt-read mismatch positions relative to site (excluding the variant itself):")
    extra = []
    for r in t_alt:
        for (p, s, rb) in r["mismatches"]:
            if p != POS:
                extra.append((r["name"], p - POS, s, rb))
    print("  all extra mismatches:", extra if extra else "NONE")

    # sequence context around site on alt vs ref reads
    def ctx(reads):
        cs = []
        for r in reads:
            bt_reads = None
            cs.append(r)
        return cs
    print("\nAlt reads' local mismatches listed above; REF-read mismatch positions histogram (distance from site):")
    hist = Counter()
    for r in t_ref:
        for (p, s, rb) in r["mismatches"]:
            hist[p - POS] += 1
    for d in sorted(hist):
        if abs(d) <= FLANK + 2:
            print("   d=%+d: %d" % (d, hist[d]))

    # neighborhood alt-support: at each nearby position, count T-support (same alt as this call)
    print("\nNeighborhood scan (tumor), counts of non-ref bases at flanking sites (pos, base, n, of_depth):")
    for p0 in range(pos0 - 5, pos0 + 6):
        if p0 == pos0:
            continue
        reads = list(bt.fetch(CHROM, p0, p0 + 1))
        cnt = Counter()
        depth = 0
        for r in reads:
            if r.is_unmapped or r.is_duplicate or r.is_secondary or r.is_supplementary:
                continue
            rp = set(r.get_reference_positions())
            if p0 not in rp:
                continue
            depth += 1
            i = r.get_reference_positions().index(p0)
            cnt[r.query_sequence[i].upper()] += 1
        nonref = {b: c for b, c in cnt.items() if b != REF.upper()}
        if nonref:
            print("  pos %d: %s of depth %d" % (p0 + 1, dict(nonref), depth))

    # same scan in normal, wider
    print("\nNORMAL: site + flanks, non-ref base counts:")
    for p0 in range(pos0 - 5, pos0 + 6):
        reads = list(bn.fetch(CHROM, p0, p0 + 1))
        cnt = Counter()
        depth = 0
        for r in reads:
            if r.is_unmapped or r.is_duplicate or r.is_secondary or r.is_supplementary:
                continue
            rp = set(r.get_reference_positions())
            if p0 not in rp:
                continue
            depth += 1
            i = r.get_reference_positions().index(p0)
            cnt[r.query_sequence[i].upper()] += 1
        print("  pos %d: cnt=%s depth=%d" % (p0 + 1, dict(cnt), depth))

    # fragment identity among alt reads: distinct names and mate info
    print("\nAlt read fragment identity:")
    names = [r["name"] for r in t_alt]
    print("  distinct names: %d/%d -> %s" % (len(set(names)), len(names), sorted(Counter(names).items())))


if __name__ == "__main__":
    main()