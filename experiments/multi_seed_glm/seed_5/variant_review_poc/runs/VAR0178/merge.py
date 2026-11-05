import json
ev = json.load(open("evidence.json"))
ev["custom_features"] = json.load(open("custom_view.json"))
ev["alt_read_mismatch_context"] = {
 "method": "tumor consensus +/-60bp; per-alt-read mismatches within window (pos, read base, consensus ref, baseq)",
 "reads": [
  {"name":"K00139:315:HKKFGBBXX:7:2224:12865:14924","end_dist":13,"alt_call_bq":11,
   "mismatches":[[18745244,"A","C",11],[18745250,"A","T",11],[18745251,"A","G",11]]},
  {"name":"K00139:315:HKKFGBBXX:1:2114:26050:32099","end_dist":27,"alt_call_bq":11,
   "mismatches":[[18745244,"A","C",11],[18745247,"A","G",11],[18745250,"A","T",11],[18745251,"A","G",22]]},
  {"name":"K00139:315:HKKFGBBXX:3:2214:18782:41663","end_dist":16,"alt_call_bq":42,
   "mismatches":[[18745234,"T","G",27],[18745244,"A","C",42],[18745247,"A","G",37],[18745250,"A","T",42],[18745251,"A","G",42]]},
  {"name":"K00139:315:HKKFGBBXX:5:1120:28435:8735","end_dist":10,"alt_call_bq":22,
   "mismatches":[[18745244,"A","C",22],[18745247,"A","G",11]]}]}
json.dump(ev, open("evidence.json","w"), indent=2)
print("merged")
