"""Inspect the MATES of the 4 tumor alt reads: their MD mismatch pattern near the
variant and further along, to tell whether the divergent C->T haplotype extends
through the molecules (systematic divergence) or is locus-local."""
import json, re, sys, time
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

QNAMES = {"K00139:315:HKKFGBBXX:3:2224:26740:23696",
          "K00139:315:HKKFGBBXX:5:1207:14601:44335",
          "K00139:315:HKKFGBBXX:7:2106:29003:7856",
          "K00139:315:HKKFGBBXX:1:1220:27481:19213"}
POS0 = 67282064 - 1

def once(bam):
    recs = []
    for col in bam.pileup("chr5", POS0, POS0 + 1, truncate=True, stepper="nofilter",
                          max_depth=1_000_000, min_base_quality=0, ignore_overlaps=False):
        if col.reference_pos != POS0: continue
        for pr in col.pileups:
            aln = pr.alignment
            if aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail: continue
            if aln.query_name not in QNAMES: continue
            try: md = aln.get_tag("MD")
            except KeyError: md = None
            # mate: mate_start known; we need its MD -> re-pileup at mate locus later.
            print("read", aln.query_name, "start", aln.reference_start + 1,
                  "mate_start", aln.next_reference_start + 1 if aln.next_reference_start >= 0 else None,
                  "mq", aln.mapping_quality, "md", md)
            recs.append({"name": aln.query_name, "mate_start": aln.next_reference_start + 1})
    return recs

def mate_profile(bam, mate_start, qlen=150):
    """pileup columns over the mate's span; per position, the mate's base and NM-ish info via MD of that alignment"""
    pass

out = {}
for opener, tag in ((bam_access.open_tumor, "tumor"),):
    recs, last = None, None
    for attempt in range(6):
        bam = opener()
        try:
            recs = once(bam); break
        except Exception as e:
            last = e; recs = None
        finally:
            try: bam.close()
            except Exception: pass
        time.sleep(4)
    if recs is None: raise SystemExit(f"failed: {last}")
    # now profile each mate region with one pileup over its span and MD parse
    for r in recs:
        ms0 = r["mate_start"] - 1
        bam = opener()
        try:
            for aln in bam.fetch("chr5", ms0 - 5, ms0 + 160):
                if aln.query_name != r["name"]: continue
                if not aln.is_reverse and not aln.is_read1 and aln.reference_start >= ms0 - 5:
                    pass
                # pick alignment that overlaps mate_start and is not the one at POS0
                if aln.reference_start == POS0 and aln.reference_start != ms0:
                    continue
                try: md = aln.get_tag("MD")
                except KeyError: md = None
                try: nm = int(aln.get_tag("NM"))
                except KeyError: nm = None
                r.setdefault("aligns", []).append({
                    "ref_start_1based": aln.reference_start + 1, "qlen": aln.query_length,
                    "strand": "-" if aln.is_reverse else "+", "mapq": aln.mapping_quality,
                    "nm": nm, "md": md})
                # C->T count within read: parse MD (letters = REF bases at mismatches)
                if md:
                    toks = re.findall(r"\d+|[A-Za-z]+", md)
                    pos = aln.reference_start
                    ct = other = 0
                    endmism = []
                    for t in toks:
                        if t[0].isdigit(): pos += int(t)
                        elif t[0] == "^": pos += len(t)
                        else:
                            for ch in t:
                                if ch in "CT":
                                    ct += 1
                                else:
                                    other += 1
                                if ch in "CT" and aln.query_qualities is not None:
                                    # find query pos
                                    pass
                                pos += 1
                    r["aligns"][-1]["md_C_or_T_mism"] = ct
                    r["aligns"][-1]["md_other_mism"] = other
        except Exception as e:
            r["error"] = str(e)
        finally:
            try: bam.close()
            except Exception: pass
    out[tag] = recs

path = "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/runs/VAR0252/mate_check.json"
with open(path, "w") as fh: json.dump(out, fh, indent=2)
print(json.dumps(out, indent=2))
