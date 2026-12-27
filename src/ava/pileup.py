"""Read-level pileup feature extractor for candidate somatic SNVs."""

from __future__ import annotations

import argparse
import json
import statistics
from collections.abc import Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import pysam
from scipy.stats import fisher_exact

from ava.bam import open_normal, open_tumor

END_NEAR = 5
END_NEAR_SOP = 30
ALT_READ_TABLE_LIMIT = 200
CIGAR_SOFT_CLIP = 4
_SNV_BASES = frozenset({"A", "C", "G", "T"})


@dataclass(frozen=True, slots=True)
class _ReadRecord:
    """Per-read attributes collected at a single pileup locus."""

    base: str | None
    bq: int | None
    mapq: int
    is_rev: bool
    end_dist: int | None
    nm: int | None
    softclip: int
    is_dup: bool
    is_secondary: bool
    is_supp: bool
    is_qcfail: bool
    proper_pair: bool
    ref_start: int
    del_or_skip: bool

    @property
    def is_usable(self) -> bool:
        """Return whether the read is a primary, non-duplicate, QC-passing alignment."""
        return not (self.is_secondary or self.is_supp or self.is_dup or self.is_qcfail)


def _aggregate(values: Sequence[int | None]) -> dict[str, int | float | None]:
    """Return count, mean, median, min, and max for non-null integer values."""
    clean = [v for v in values if v is not None]
    if not clean:
        return {"n": 0, "mean": None, "median": None, "min": None, "max": None}
    return {
        "n": len(clean),
        "mean": round(float(statistics.mean(clean)), 3),
        "median": round(float(statistics.median(clean)), 3),
        "min": float(min(clean)),
        "max": float(max(clean)),
    }


def _collect_reads(
    bam: pysam.AlignmentFile, chrom: str, pos0: int
) -> list[_ReadRecord]:
    """Return per-read records overlapping 0-based `chrom:pos0` in `bam`."""
    reads: list[_ReadRecord] = []
    for col in bam.pileup(
        chrom,
        pos0,
        pos0 + 1,
        truncate=True,
        stepper="nofilter",
        max_depth=1_000_000,
        min_base_quality=0,
        ignore_overlaps=False,
    ):
        if col.reference_pos != pos0:
            continue
        for pr in col.pileups:
            aln = pr.alignment
            qpos = pr.query_position
            base: str | None = None
            bq: int | None = None
            end_dist: int | None = None
            if qpos is not None and aln.query_sequence is not None:
                base = aln.query_sequence[qpos].upper()
                if aln.query_qualities is not None:
                    bq = int(aln.query_qualities[qpos])
                qlen = aln.query_length or len(aln.query_sequence)
                end_dist = min(qpos, qlen - 1 - qpos)
            try:
                raw_nm = aln.get_tag("NM")
                nm: int | None = int(raw_nm) if isinstance(raw_nm, int) else None
            except KeyError:
                nm = None
            softclip = (
                sum(length for op, length in aln.cigartuples if op == CIGAR_SOFT_CLIP)
                if aln.cigartuples is not None
                else 0
            )
            reads.append(
                _ReadRecord(
                    base=base,
                    bq=bq,
                    mapq=int(aln.mapping_quality),
                    is_rev=bool(aln.is_reverse),
                    end_dist=end_dist,
                    nm=nm,
                    softclip=softclip,
                    is_dup=bool(aln.is_duplicate),
                    is_secondary=bool(aln.is_secondary),
                    is_supp=bool(aln.is_supplementary),
                    is_qcfail=bool(aln.is_qcfail),
                    proper_pair=bool(aln.is_proper_pair),
                    ref_start=int(aln.reference_start),
                    del_or_skip=qpos is None,
                )
            )
    return reads


def profile_sample(
    bam: pysam.AlignmentFile,
    chrom: str,
    pos: int,
    ref: str,
    alt: str,
) -> dict[str, Any]:
    """Return read-level pileup features for `ref > alt` at 1-based `chrom:pos`."""
    if pos < 1:
        raise ValueError(f"pos must be >= 1, got {pos}")
    ref_base = ref.upper()
    alt_base = alt.upper()
    if ref_base not in _SNV_BASES or alt_base not in _SNV_BASES or ref_base == alt_base:
        raise ValueError(
            "ref and alt must be distinct single DNA bases (A/C/G/T), "
            f"got {ref!r}>{alt!r}"
        )
    reads = _collect_reads(bam, chrom, pos - 1)

    primary = [r for r in reads if r.is_usable and not r.del_or_skip]
    ref_reads = [r for r in primary if r.base == ref_base]
    alt_reads = [r for r in primary if r.base == alt_base]
    other_reads = [
        r for r in primary if r.base not in (ref_base, alt_base) and r.base is not None
    ]
    n_ref, n_alt, n_other = len(ref_reads), len(alt_reads), len(other_reads)
    denom = n_ref + n_alt
    vaf = round(n_alt / denom, 4) if denom else None

    alt_fwd = sum(1 for r in alt_reads if not r.is_rev)
    alt_rev = n_alt - alt_fwd
    ref_fwd = sum(1 for r in ref_reads if not r.is_rev)
    ref_rev = n_ref - ref_fwd
    sb_p: float | None = None
    if n_alt and n_ref:
        result = fisher_exact([[alt_fwd, alt_rev], [ref_fwd, ref_rev]])
        sb_p = round(float(result.pvalue), 5)

    end_dists = [r.end_dist for r in alt_reads if r.end_dist is not None]
    near_end = sum(1 for d in end_dists if d <= END_NEAR)
    near_end_sop = sum(1 for d in end_dists if d <= END_NEAR_SOP)
    distinct_starts = len({r.ref_start for r in alt_reads})

    return {
        "total_reads_at_site": len(reads),
        "primary_depth": n_ref + n_alt + n_other,
        "ref_count": n_ref,
        "alt_count": n_alt,
        "other_base_count": n_other,
        "del_or_skip_count": sum(1 for r in reads if r.del_or_skip),
        "vaf_from_reads": vaf,
        "alt_strand_fwd": alt_fwd,
        "alt_strand_rev": alt_rev,
        "ref_strand_fwd": ref_fwd,
        "ref_strand_rev": ref_rev,
        "strand_bias_fisher_p": sb_p,
        "alt_baseq": _aggregate([r.bq for r in alt_reads]),
        "ref_baseq": _aggregate([r.bq for r in ref_reads]),
        "alt_baseq_lt20": sum(1 for r in alt_reads if r.bq is not None and r.bq < 20),
        "alt_mapq": _aggregate([r.mapq for r in alt_reads]),
        "ref_mapq": _aggregate([r.mapq for r in ref_reads]),
        "alt_mapq0_count": sum(1 for r in alt_reads if r.mapq == 0),
        "alt_mapq_lt20": sum(1 for r in alt_reads if r.mapq < 20),
        "alt_readend_dist": _aggregate(end_dists),
        "alt_within_5bp_of_end": near_end,
        "alt_frac_near_end": round(near_end / n_alt, 3) if n_alt else None,
        "alt_within_30bp_of_end": near_end_sop,
        "alt_frac_near_end_30": round(near_end_sop / n_alt, 3) if n_alt else None,
        "alt_nm": _aggregate([r.nm for r in alt_reads]),
        "alt_softclip": _aggregate([r.softclip for r in alt_reads]),
        "alt_softclipped_reads": sum(1 for r in alt_reads if r.softclip > 0),
        "alt_distinct_fragment_starts": distinct_starts,
        "alt_frac_distinct_starts": round(distinct_starts / n_alt, 3)
        if n_alt
        else None,
        "alt_proper_pair": sum(1 for r in alt_reads if r.proper_pair),
        "alt_duplicate_reads": sum(1 for r in reads if r.base == alt_base and r.is_dup),
        "alt_secondary_or_supp_reads": sum(
            1 for r in reads if r.base == alt_base and (r.is_secondary or r.is_supp)
        ),
        "alt_read_table": [
            {
                "strand": "-" if r.is_rev else "+",
                "bq": r.bq,
                "mapq": r.mapq,
                "end_dist": r.end_dist,
                "nm": r.nm,
                "softclip": r.softclip,
                "ref_start": r.ref_start,
            }
            for r in alt_reads[:ALT_READ_TABLE_LIMIT]
        ],
    }


def build_variant_report(
    tumor_bam: pysam.AlignmentFile,
    normal_bam: pysam.AlignmentFile,
    chrom: str,
    pos: int,
    ref: str,
    alt: str,
    *,
    variant_id: str | None = None,
    genome: str | None = None,
    note: str | None = None,
) -> dict[str, Any]:
    """Return the tumor and normal pileup feature report from open BAM handles."""
    tumor = profile_sample(tumor_bam, chrom, pos, ref, alt)
    normal = profile_sample(normal_bam, chrom, pos, ref, alt)
    report: dict[str, Any] = {
        "variant_id": variant_id,
        "locus": f"{chrom}:{pos}",
        "chrom": chrom,
        "pos": pos,
        "ref": ref.upper(),
        "alt": alt.upper(),
        "genome": genome,
        "coord": "1-based",
        "end_near_bp": END_NEAR,
        "end_near_sop_bp": END_NEAR_SOP,
        "samples": ["tumor", "normal"],
        "tumor": tumor,
        "normal": normal,
        "somatic_check": {
            "tumor_vaf": tumor["vaf_from_reads"],
            "tumor_alt": tumor["alt_count"],
            "normal_vaf": normal["vaf_from_reads"],
            "normal_alt": normal["alt_count"],
            "normal_depth": normal["primary_depth"],
        },
    }
    if note is not None:
        report["note"] = note
    return report


def extract_variant_report(
    chrom: str,
    pos: int,
    ref: str,
    alt: str,
    *,
    variant_id: str | None = None,
    genome: str | None = None,
    tumor_bam: str | Path | None = None,
    tumor_bai: str | Path | None = None,
    normal_bam: str | Path | None = None,
    normal_bai: str | Path | None = None,
) -> dict[str, Any]:
    """Return the tumor and normal pileup feature report for a candidate SNV."""
    with (
        open_tumor(tumor_bam, tumor_bai) as bt,
        open_normal(normal_bam, normal_bai) as bn,
    ):
        return build_variant_report(
            bt,
            bn,
            chrom,
            pos,
            ref,
            alt,
            variant_id=variant_id,
            genome=genome,
            note=(
                "Feature extractor output only; no verdict. For extra views, open "
                "the alignment files with: from ava.bam import open_tumor, open_normal"
            ),
        )


def _format_summary(tag: str, stats: dict[str, Any]) -> str:
    """Return a compact one-line summary of pileup features for one sample."""
    return (
        f"{tag} depth={stats['primary_depth']} ref={stats['ref_count']} "
        f"alt={stats['alt_count']} vaf={stats['vaf_from_reads']} "
        f"strand(f/r)={stats['alt_strand_fwd']}/{stats['alt_strand_rev']} "
        f"SBp={stats['strand_bias_fisher_p']} "
        f"altBQ(med/min)={stats['alt_baseq']['median']}/{stats['alt_baseq']['min']} "
        f"BQ<20={stats['alt_baseq_lt20']} altMQ(med)={stats['alt_mapq']['median']} "
        f"MQ0={stats['alt_mapq0_count']} "
        f"nearEnd={stats['alt_within_5bp_of_end']}/{stats['alt_count']} "
        f"NM(med/max)={stats['alt_nm']['median']}/{stats['alt_nm']['max']} "
        f"softclip={stats['alt_softclipped_reads']} "
        f"distinctStarts={stats['alt_distinct_fragment_starts']}/{stats['alt_count']} "
        f"dup={stats['alt_duplicate_reads']} "
        f"sec/supp={stats['alt_secondary_or_supp_reads']}"
    )


def main() -> None:
    """Parse CLI arguments, write the pileup report JSON, and print a summary."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--chrom", required=True)
    parser.add_argument("--pos", required=True, type=int, help="1-based position")
    parser.add_argument("--ref", required=True)
    parser.add_argument("--alt", required=True)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--variant-id", "--variant_id", dest="variant_id", default=None)
    parser.add_argument("--genome", default=None)
    parser.add_argument("--tumor-bam", default=None)
    parser.add_argument("--tumor-bai", default=None)
    parser.add_argument("--normal-bam", default=None)
    parser.add_argument("--normal-bai", default=None)
    args = parser.parse_args()

    report = extract_variant_report(
        args.chrom,
        args.pos,
        args.ref,
        args.alt,
        variant_id=args.variant_id,
        genome=args.genome,
        tumor_bam=args.tumor_bam,
        tumor_bai=args.tumor_bai,
        normal_bam=args.normal_bam,
        normal_bai=args.normal_bai,
    )
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(report, indent=2) + "\n")

    prefix = f"{report['variant_id']} " if report["variant_id"] is not None else ""
    print(
        f"# {prefix}{report['locus']} "
        f"{report['ref']}>{report['alt']} (full record: {args.out})"
    )
    print(_format_summary("TUMOR ", report["tumor"]))
    print(_format_summary("NORMAL", report["normal"]))
    n_rows = len(report["tumor"]["alt_read_table"])
    print(f"# per-read alt table ({n_rows} tumor rows) is in --out JSON.")


if __name__ == "__main__":
    main()
