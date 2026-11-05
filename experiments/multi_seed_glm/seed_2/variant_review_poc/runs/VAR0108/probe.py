#!/usr/bin/env python
"""Probe: retry logic for remote BAM access at the VAR0108 locus."""
import sys, os, time
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import pysam
import bam_access

CHROM, POS = "chr2", 99761202
pos0 = POS - 1

def try_fetch():
    bam = bam_access.open_tumor()
    try:
        n = 0
        for r in bam.fetch(CHROM, pos0 - 50, pos0 + 1):
            n += 1
        return ("fetch", n, None)
    except Exception as e:
        return ("fetch", None, repr(e))
    finally:
        try:
            bam.close()
        except Exception:
            pass

for i in range(5):
    tag, n, err = try_fetch()
    print(f"attempt {i}: sample={tag} n_reads={n} err={err}")
    if err is None:
        break
    time.sleep(5 * (i + 1))