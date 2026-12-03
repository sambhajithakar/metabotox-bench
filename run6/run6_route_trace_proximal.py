import importlib.util, os, csv
from rdkit import Chem, RDLogger
RDLogger.DisableLog("rdApp.*")
ADME=os.path.dirname(os.path.abspath('.'))
ADME='/mnt/project-files/adme'
spec=importlib.util.spec_from_file_location("r2",os.path.join(ADME,"run2/run2_gloryx_rules_recall.py"))
m=importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
rx,_=m.load_rules(os.path.join(ADME,"run2/gloryx_reactionrules.csv"))

def step(smi):
    """returns {inchikey: (frag_smiles, [rule names that produced it])}"""
    mol=Chem.MolFromSmiles(smi); molh=Chem.AddHs(mol); out={}
    for name,subset,prio,rxn in rx:
        try: ps=rxn.RunReactants((molh,))
        except Exception: continue
        for prods in ps:
            for p in prods:
                try:
                    p.UpdatePropertyCache(strict=False); Chem.SanitizeMol(p)
                    clean=Chem.MolFromSmiles(Chem.MolToSmiles(Chem.RemoveHs(p)))
                except Exception: continue
                if clean is None: continue
                for f in Chem.GetMolFrags(clean,asMols=True):
                    k=m.inchikey_from_mol(f)
                    if k: out.setdefault(k,[Chem.MolToSmiles(f),set()])[1].add(f"{name} [{prio}]")
    return out

CASES=[("aldophosphamide","O=P(N(CCCl)CCCl)(N)OCCC=O","acrolein","C=CC=O"),
       ("felbamate-aldehyde","O=CC(COC(N)=O)c1ccccc1","atropaldehyde","C=C(C=O)c1ccccc1"),
       ("cyclophosphamide","O=P1(N(CCCl)CCCl)NCCCO1","aldophosphamide","O=P(N(CCCl)CCCl)(N)OCCC=O"),
       ("felbamate","NC(=O)OCC(COC(N)=O)c1ccccc1","felbamate-aldehyde","O=CC(COC(N)=O)c1ccccc1")]
for label,start,tname,tsmi in CASES:
    tk=m.inchikey(tsmi); g1=step(start)
    print(f"\n### {label} -> {tname}")
    if tk in g1:
        print("  REACHED IN 1 STEP by:", "; ".join(sorted(g1[tk][1])))
    else:
        print("  not in 1 step. searching 2 steps...")
        found=[]
        for k,(s,rules) in list(g1.items()):
            g2=step(s)
            if tk in g2:
                found.append((s,sorted(rules),sorted(g2[tk][1])))
        if not found: print("  NOT reachable in 2 steps")
        for s,r1,r2 in found[:6]:
            print(f"  via {s}\n      step1: {'; '.join(r1)}\n      step2: {'; '.join(r2)}")
