import json
ev = json.load(open("evidence.json"))
pos = ev["pos"]
for r in ev["tumor"]["alt_read_table"]:
    off = pos - r["ref_start"]  # 1-based offset of locus from left end
    print(r["strand"], "left_offset=", off, "end_dist=", r["end_dist"], "nm=", r["nm"])
