import csv,os
ADME='/mnt/project-files/adme'
rows={}
for d in (1,2,3,4,5):
    f=os.path.join(ADME,f"run2/run2_results_d{d}.csv")
    if not os.path.exists(f):
        f=os.path.join(ADME,f"run2/run2_residual_d{d}.csv")
    if not os.path.exists(f): continue
    for r in csv.DictReader(open(f)):
        k=(r['drug_name'],r['toxic_species_name'])
        rows.setdefault(k,{})[d]=(r['gloryx_rules_hit_full'],r['gloryx_rules_bag_size'],r.get('gloryx_rules_note',''))
for k,v in rows.items():
    first=min([d for d,x in v.items() if x[0]=='True'],default=None)
    print(f"{k[0][:18]:18s} {k[1][:30]:30s} first_hit_depth={first}  " +
          " ".join(f"d{d}:{x[0][0]}/{x[1]}" for d,x in sorted(v.items())))
