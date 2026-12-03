#!/usr/bin/env python3
"""
Run 7 — build the combined structure table for the expanded gold set.

3 December 2026.

Output is in exactly the format Run 1's harness reads
(drug_name,parent_smiles,toxic_species_name,toxic_species_smiles,notes) plus two
extra columns the harness ignores and the Run 7 analysis uses:

    cohort    n18 | new      which set a row belongs to. The n=18 rows are carried
                            through UNCHANGED so the old numbers can be reproduced
                            from this same file and reported beside the new ones.
    measured  Y | N          whether the row belongs in a measured denominator at all.

`measured = N` is used for two rows and for one reason: the bioactivating chemistry is
outside what any organic metabolite enumerator represents, so scoring them as misses would
be scoring the tools for not being something they do not claim to be. This is the same
principle that kept methanol out of the deployed-GLORYx arm in Run 4.

    dichloromethane -> carbon monoxide     the product is a diatomic gas acting as a
                                           haem ligand; no reaction rule can emit it
    arsenite -> monomethylarsonous acid    arsenic methylation; absent from every
                                           organic rule vocabulary

Both stay in the gold set and both are reported as exclusions with their reason, never
dropped quietly.

Sources, neither of them retyped here:
  - the n=18 rows: ../run1/gold_set_structures_v0.1.csv, read as-is
  - the new rows:  ../expansion_dec2026/gold_set_candidates_v0.4.csv, verdict == PASS
                   and structure_status == available
"""
import csv
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
OLD = os.path.join(HERE, "..", "run1", "gold_set_structures_v0.1.csv")
NEW = os.path.join(HERE, "..", "expansion_dec2026", "gold_set_candidates_v0.4.csv")
OUT = os.path.join(HERE, "run7_structures.csv")

# rows whose chemistry is outside every arm's vocabulary; see module docstring
NOT_MEASURED = {
    "carbon monoxide": "product is a diatomic gas; no reaction rule can emit it",
    "monomethylarsonous acid (MMA(III))": "arsenic methylation; absent from all organic "
                                          "rule vocabularies",
}

FIELDS = ["drug_name", "parent_smiles", "toxic_species_name", "toxic_species_smiles",
          "cohort", "measured", "not_measured_reason", "notes"]


def main():
    out_rows = []

    with open(OLD, newline="") as fh:
        for r in csv.DictReader(fh):
            out_rows.append({
                "drug_name": r["drug_name"],
                "parent_smiles": r["parent_smiles"],
                "toxic_species_name": r["toxic_species_name"],
                "toxic_species_smiles": r["toxic_species_smiles"],
                "cohort": "n18",
                "measured": "Y",
                "not_measured_reason": "",
                "notes": r.get("notes", ""),
            })
    n_old = len(out_rows)

    with open(NEW, newline="") as fh:
        for r in csv.DictReader(fh):
            if r["criteria_verdict"] != "PASS":
                continue
            if r["structure_status"] != "available":
                continue
            species = r["toxic_species"]
            reason = NOT_MEASURED.get(species, "")
            out_rows.append({
                "drug_name": r["drug_name"],
                "parent_smiles": r["parent_smiles"],
                "toxic_species_name": species,
                "toxic_species_smiles": r["toxic_species_smiles"],
                "cohort": "new",
                "measured": "N" if reason else "Y",
                "not_measured_reason": reason,
                "notes": f"route={r['structure_route']}; pmid={r['primary_pmid']}",
            })
    n_new = len(out_rows) - n_old

    if n_new == 0:
        sys.exit("no new rows picked up — check the expansion CSV's verdict column")

    with open(OUT, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=FIELDS)
        w.writeheader()
        w.writerows(out_rows)

    meas = [r for r in out_rows if r["measured"] == "Y"]
    print(f"wrote {OUT}")
    print(f"  rows from n=18 cohort : {n_old}  (18 transformations + 4 parent-is-hazard)")
    print(f"  rows from expansion   : {n_new}")
    print(f"  total rows            : {len(out_rows)}")
    print(f"  measured = Y          : {len(meas)}")
    for r in out_rows:
        if r["measured"] == "N":
            print(f"  NOT MEASURED: {r['drug_name']} -> {r['toxic_species_name']}"
                  f"  [{r['not_measured_reason']}]")


if __name__ == "__main__":
    main()
