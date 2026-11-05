#!/usr/bin/env python
"""VAR0229 private extractor copy -- same feature definitions as the shared script,
wrapped in a retry loop because the remote BAM streams over HTTPS were dropping
mid-iteration (bgzf/libcurl 'Failed to seek' / 'Resource busy' errors).

Changes vs the shared script (features IDENTICAL, nothing redefined):
  - profile_sample is imported verbatim from the shared extractor module.
  - robust_profile(): opens a FRESH alignment handle per attempt and retries the
    whole pileup iteration on network/OSError failures, exponential-ish backoff.
  - bam_access.open_tumor / open_normal used only via the documented helper;
    sys.path points at the shared scripts directory (read-only, not modified).
"""
import os, sys, time, json, argparse
import pysam  # noqa: F401  (shared module imports it)

SCRIPTS_DIR = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts"
sys.path.insert(0, SCRIPTS_DIR)
import bam_access
import extract_pileup_features as base

MAX_ATTEMPTS = 10
SLEEP_S = 20


def robust_profile(open_fn, name, chrom, pos1, ref, alt):
    last = None
    for attempt in range(1, MAX_ATTEMPTS + 1):
        bam = None
        try:
            bam = open_fn()
            feats = base.profile_sample(bam, chrom, pos1, ref, alt)
            bam.close()
            print(f"# {name}: ok on attempt {attempt}", flush=True)
            return feats
        except Exception as e:  # transient network / htslib failure -> retry fresh
            last = e
            try:
                if bam is not None:
                    bam.close()
            except Exception:
                pass
            print(f"# {name}: attempt {attempt} failed ({type(e).__name__}: {e}); retrying "
                  f"in {SLEEP_S}s", flush=True)
            time.sleep(SLEEP_S)
    raise RuntimeError(f"{name}: all {MAX_ATTEMPTS} attempts failed") from last


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--chrom", required=True)
    ap.add_argument("--pos", required=True, type=int)
    ap.add_argument("--ref", required=True)
    ap.add_argument("--alt", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--variant_id", default=None)
    a = ap.parse_args()

    report = dict(
        variant_id=a.variant_id, locus=f"{a.chrom}:{a.pos}", chrom=a.chrom, pos=a.pos,
        ref=a.ref.upper(), alt=a.alt.upper(), genome="GRCh38", coord="1-based",
        end_near_bp=base.END_NEAR, end_near_sop_bp=base.END_NEAR_SOP,
        samples=["tumor", "normal"],
        note=("Private extractor copy (retry-wrapped, identical feature definitions; "
              "see file header for what changed)."),
    )
    report["tumor"] = robust_profile(bam_access.open_tumor, "tumor", a.chrom, a.pos, a.ref, a.alt)
    report["normal"] = robust_profile(bam_access.open_normal, "normal", a.chrom, a.pos, a.ref, a.alt)
    report["somatic_check"] = dict(
        tumor_vaf=report["tumor"]["vaf_from_reads"], tumor_alt=report["tumor"]["alt_count"],
        normal_vaf=report["normal"]["vaf_from_reads"], normal_alt=report["normal"]["alt_count"],
        normal_depth=report["normal"]["primary_depth"])
    with open(a.out, "w") as fh:
        json.dump(report, fh, indent=2)
    print(f"# wrote {a.out}")


if __name__ == "__main__":
    main()