"""Run 4: GLORYx AS DEPLOYED (NERDD server, FAME 3 SoM + priority scoring)
vs the GLORYx RULE SET measured exhaustively in Run 2.
Conventions kept identical to Run 1/2: parent stays IN the bag; full-InChIKey
and skeleton matching; a tool error is NOT a miss."""
import csv, json, collections
from rdkit import Chem, RDLogger
RDLogger.DisableLog("rdApp.*")
GOLD="/mnt/project-files/adme/deposit/metabotox-bench/run1/gold_set_structures_v0.1.csv"
RUN2="/mnt/project-files/adme/deposit/metabotox-bench/run2/run2_results_d2.csv"

def keys(smi):
    m=Chem.MolFromSmiles(smi)
    if m is None: return None,None
    k=Chem.MolToInchiKey(m) or ""
    return (k or None), (k.split("-")[0] if k else None)

rows=list(csv.DictReader(open(GOLD)))
r2={(r["drug_name"],r["toxic_species_name"]):r for r in csv.DictReader(open(RUN2))}
recs=json.load(open("run4_raw_results.json"))

bags=collections.defaultdict(set); errs={}; nmet=collections.Counter()
for r in recs:
    i=r["mol_id"]
    if r.get("problems"): errs[i]=r["problems"]
    s=r.get("metabolite_smiles")
    if s: bags[i].add(s); nmet[i]+=1

out=[]
for i,row in enumerate(rows):
    # parent IN the bag (Run 2 trap 2)
    bag=set(bags.get(i,set())) | {row["parent_smiles"]}
    tk,ts=keys(row["toxic_species_smiles"])
    pk=set(); ps=set()
    for s in bag:
        k,sk=keys(s)
        if k: pk.add(k); ps.add(sk)
    err = i in errs
    k2=(row["drug_name"],row["toxic_species_name"])
    rule_hit = r2[k2]["gloryx_rules_hit_full"]=="True"
    out.append({
      "drug_name":row["drug_name"],"toxic_species_name":row["toxic_species_name"],
      "parent_is_toxic_species":r2[k2]["parent_is_toxic_species"],
      "status":"tool_error" if err else "evaluated",
      "toxic_inchikey":tk,
      "gloryx_deployed_hit_full": None if err else (tk in pk),
      "gloryx_deployed_hit_skeleton": None if err else (ts in ps),
      "gloryx_deployed_bag_size": len(bag),
      "gloryx_rules_d2_hit_full": rule_hit,
      "gloryx_rules_d2_bag_size": int(r2[k2]["gloryx_rules_bag_size"]),
      "server_problem": json.dumps(errs[i]) if err else "",
    })

with open("run4_results.csv","w",newline="") as f:
    w=csv.DictWriter(f, fieldnames=list(out[0].keys())); w.writeheader(); w.writerows(out)

real=[o for o in out if o["parent_is_toxic_species"]=="False"]
ctrl=[o for o in out if o["parent_is_toxic_species"]=="True"]
ev=[o for o in real if o["status"]=="evaluated"]
err=[o for o in real if o["status"]=="tool_error"]

print("=== SANITY GATE ===")
g=[o for o in out if o["drug_name"]=="Acetaminophen"][0]
print(" paracetamol -> NAPQI:", "PASS" if g["gloryx_deployed_hit_full"] else "FAIL")
print(" 4 parent-driven controls recovered:",
      sum(1 for o in ctrl if o["gloryx_deployed_hit_full"]), "/", len(ctrl))
print("\n=== TOOL ERRORS (not misses) ===")
for o in err: print(" ", o["drug_name"], "->", o["toxic_species_name"], o["server_problem"][:90])
print("\n=== COVERAGE, evaluable toxic species (n=%d) ===" % len(ev))
dep=sum(1 for o in ev if o["gloryx_deployed_hit_full"])
rul=sum(1 for o in ev if o["gloryx_rules_d2_hit_full"])
print(" GLORYx AS DEPLOYED : %d/%d = %.1f%%   mean candidate set %.1f"
      % (dep,len(ev),100*dep/len(ev), sum(o["gloryx_deployed_bag_size"] for o in ev)/len(ev)))
print(" GLORYx RULE SET d2 : %d/%d = %.1f%%   mean candidate set %.1f"
      % (rul,len(ev),100*rul/len(ev), sum(o["gloryx_rules_d2_bag_size"] for o in ev)/len(ev)))
print("\n=== DISCORDANCE (rules reach it, deployed tool does not) ===")
a=[o for o in ev if o["gloryx_rules_d2_hit_full"] and not o["gloryx_deployed_hit_full"]]
b=[o for o in ev if o["gloryx_deployed_hit_full"] and not o["gloryx_rules_d2_hit_full"]]
for o in a: print("  rules+ / deployed- :", o["drug_name"], "->", o["toxic_species_name"])
for o in b: print("  deployed+ / rules- :", o["drug_name"], "->", o["toxic_species_name"])
print(" discordant: %d vs %d" % (len(a),len(b)))
if len(b)==0 and len(a)>0:
    from math import comb
    n=len(a)+len(b); p=2*sum(comb(n,k) for k in range(0,min(len(a),len(b))+1))/2**n
    print(" exact binomial (McNemar) two-sided p = %.5f" % p)
    print(" direction: one-directional, strictly nested")
