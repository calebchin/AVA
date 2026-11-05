#!/usr/bin/env python
"""Custom probe for VAR0306 chr15:29835375 G>C.
Views beyond the shared extractor:
  A. base composition per offset -20..+20 (tumor vs normal) -> isolated change or run of diffs?
  B. CIGAR indel/softclip read counts among locus-spanning reads per sample
  C. NM distribution of locus-spanning primary reads, tumor vs normal
  D. fragment concordance: fragments with both mates spanning the locus, mate base pairs
  E. insert size (abs TLEN) of alt-bearing tumor reads
Prints a JSON report to stdout.
"""
import sys, json, time, statistics as st
from collections import Counter

sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CHROM, POS1, REF, ALT = "chr15", 29835375, "G", "C"
POS0 = POS1 - 1
FLANK = 20


def base_at(aln, pos0):
    rps = aln.get_reference_positions()
    try:
        i = rps.index(pos0)
    except ValueError:
        return None
    if aln.query_sequence is None:
        return None
    return aln.query_sequence[i].upper()


def profile_one_sample(bam):
    def collect():
        out = []
        for col in bam.pileup(CHROM, POS0, POS0 + 1, truncate=True, stepper="nofilter",
                              max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
            if col.reference_pos != POS0:
                continue
            for pr in col.pileups:
                aln = pr.alignment
                if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail:
                    continue
                out.append(aln)
        return out
    spanning = collect()

    # C: NM distribution over spanning reads
    nms = [a.get_tag("NM") for a in spanning if a.get_tag("NM", None) is not None]

    # D: fragment concordance
    by_name = {}
    for a in spanning:
        by_name.setdefault(a.query_name, []).append(a)
    pair_bases = []
    for name, group in by_name.items():
        bl = [b for b in (base_at(a, POS0) for a in group) if b]
        if len(bl) >= 2:
            pair_bases.append("".join(sorted(bl)))
    conc = Counter(pair_bases)

    # E: insert size of alt-bearing reads
    isizes = sorted(abs(a.template_length) for a in spanning if base_at(a, POS0) == ALT)

    # A: per-offset base composition (-20..+20), BQ>=20, primary non-dup
    prof = {}
    for off in range(-FLANK, FLANK + 1):
        pos = POS0 + off

        def one_col(pos=pos):
            comp = Counter()
            for col in bam.pileup(CHROM, pos, pos + 1, truncate=True, stepper="nofilter",
                                  max_depth=1_000_000, min_base_quality=20, ignore_overlaps=False):
                if col.reference_pos != pos:
                    continue
                for pr in col.pileups:
                    aln = pr.alignment
                    if aln.is_secondary or aln.is_supplementary or aln.is_duplicate:
                        continue
                    if pr.query_position is None or aln.query_sequence is None:
                        continue
                    comp[aln.query_sequence[pr.query_position].upper()] += 1
            return comp
        comp = _retry(one_col)
        prof[off] = dict(comp)

    # B: CIGAR indels inside +-(read length around) the locus, from spanning reads
    indel_reads = softclip_reads = 0
    ins_ops = Counter()
    del_ops = Counter()
    for a in spanning:
        ct = a.cigartuples or []
        if any(op in (1, 2) for op, _ in ct):
            indel_reads += 1
        if any(op == 4 and ln > 0 for op, ln in ct):
            softclip_reads += 1
        for op, ln in ct:
            if op == 1:
                ins_ops[ln] += 1
            elif op == 2:
                del_ops[ln] += 1

    return dict(
        n_spanning_primary=len(spanning),
        nm_hist={str(k): v for k, v in sorted(Counter(nms).items())},
        nm_median=st.median(nms) if nms else None,
        pair_concordance={k: v for k, v in conc.most_common()},
        tlen_min=isizes[0] if isizes else None,
        tlen_max=isizes[-1] if isizes else None,
        tlen_median=st.median(isizes) if isizes else None,
        profile={off: v for off, v in prof.items()},
        indel_reads=in_del_reads(indel_reads),
        softclip_reads=softclip_reads,
        ins_op_hist={str(k): v for k, v in sorted(ins_ops.items())},
        del_op_hist={str(k): v for k, v in sorted(del_ops.items())},
    )


def in_del_reads(x):
    return x


def _retry(fn, tries=4):
    last = None
    for i in range(tries):
        try:
            return fn()
        except Exception as e:
            last = e
            time.sleep(2 * (i + 1))
    raise last


def main():
    report = {}
    for tag, opener in (("tumor", bam_access.open_tumor), ("normal", bam_access.open_normal)):
        report[tag] = _retry(
            lambda op=opener: _retry_fn(profile_one_sample, op), tries=3)
    print(json.dumps(report, indent=1))


def _retry_fn(fn, opener, tries=4):
    last = None
    for i in range(tries):
        bam = opener()
        try:
            return fn(bam)
        except Exception as e:
            last = e
        finally:
            try:
                bam.close()
            except Exception:
                pass
        time.sleep(2 * (i + 1))
    raise last


if __name__ == "__main__":
    main()