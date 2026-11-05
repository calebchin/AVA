#!/usr/bin/env python
"""VAR0317 follow-up v2: MD-tag mismatch enumeration for the two tumor alt reads
and for a background sample of ref reads, so NM=5/6 can be located and characterized."""
import json, sys, re
sys.path.insert(0, "/Users/calebchin/Projects/AVA/current_experiment/multi_seed_glm/seed_2/variant_review_poc/scripts")
import bam_access

CHROM, POS0 = "chr18", 44569721
ALT_QNAMES = {"K00139:315:HKKFGBBXX:7:1103:10612:20162",
              "K00139:315:HKKFGBBXX:1:2117:8998:48555"}

bt = bam_access.open_tumor()

def md_mismatches(aln):
    md = None
    try:
        md = aln.get_tag("MD")
    except KeyError:
        return None
    seq = aln.query_sequence
    qual = aln.query_qualities
    poss = aln.get_reference_positions(full_length=True)
    # parse MD: numbers = matches, [ACGTN] = 1bp mismatch, ^[ACGTN]+ = deletion
    toks = re.findall(r"(\d+)|(\^[A-Za-z]+)|([A-Za-z])", md)
    ref_ptr = aln.reference_start
    out = []
    for num, dele, mm in toks:
        if num:
            ref_ptr += int(num)
        elif dele:
            out.append(dict(ref1=ref_ptr + 1, kind="del", deleted=dele.upper()))
            ref_ptr += len(dele)
        elif mm:
            i = None
            for j, rp in enumerate(poss):
                if rp == ref_ptr:
                    i = j
                    break
            out.append(dict(ref1=ref_ptr + 1, kind="mm", ref_base=mm.upper(),
                            read_base=(seq[i].upper() if (i is not None and seq) else None),
                            bq=(int(qual[i]) if (i is not None and qual is not None) else None),
                            qp_in_read=i))
            ref_ptr += 1
    return out

res = {"alt": [], "ref_background": []}
for aln in bt.fetch(CHROM, POS0 - 200, POS0 + 200):
    primary = not (aln.is_secondary or aln.is_supplementary or aln.is_duplicate or aln.is_qcfail)
    if not primary:
        continue
    if aln.query_name in ALT_QNAMES:
        res["alt"].append(dict(qname=aln.query_name, md=(lambda: None)() or None,
                               mism=md_mismatches(aln),
                               cigar=aln.cigarstring, mapq=int(aln.mapping_quality),
                               len1=aln.infer_read_length(), nm=int(aln.get_tag("NM"))))
    elif aln.reference_start <= POS0 < aln.reference_end and len(res["ref_background"]) < 15:
        res["ref_background"].append(dict(qname=aln.query_name[:20], nm=int(aln.get_tag("NM")),
                                          mapq=int(aln.mapping_quality)))

bt.close()
print(json.dumps(res, indent=2))