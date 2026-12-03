#!/usr/bin/env python
"""
Run 3 - coverage of established toxic species by BioTransformer 3.0.

WHY THIS RUN EXISTS
-------------------
The submitted manuscript states, in Limitations:

    "The two generators are not independent. One hundred and seventy-eight of
     GLORYx's 260 rules derive from SyGMa, so the three shared failures are
     weaker evidence than agreement between unrelated methods would be.
     BioTransformer and MetaPredictor were not run, for want of a Java
     artifact and model weights respectively."

BioTransformer 3.0 is a genuinely independent knowledge base, not a SyGMa
derivative. If it misses the same three species (methoxyflurane ->
dichloroacetic acid, leflunomide -> teriflunomide, benzene -> benzene oxide),
the central claim stops resting on two correlated rule sets. If it recovers
any of them, the claim must be narrowed, and that is a result too.

Matching, exclusion handling and the recall denominator are deliberately
identical to run1_generator_recall.py and run2_gloryx_rules_recall.py, so all
three generators are compared under one routine on one structure table.

Usage:
    python run3_biotransformer_recall.py \
        --structures /mnt/project-files/adme/run1/gold_set_structures_v0.1.csv \
        --jar-dir   <dir containing BioTransformer3.0_20230525.jar> \
        --steps 2 --out run3_results_s2.csv

NOTE ON EXECUTION PERMISSION
----------------------------
This script shells out to a third-party Java artifact downloaded from the
Wishart Lab Bitbucket repository. Running downloaded code is gated in this
environment and needs explicit human approval. The script is written so that
it is ready to run the moment that approval is given; it does nothing on
import.
"""

import argparse
import csv
import os
import subprocess
import sys
import tempfile
import time
from collections import Counter

try:
    from rdkit import Chem, RDLogger
    from rdkit.Chem.inchi import MolToInchiKey, INCHI_AVAILABLE
except ImportError:
    sys.exit("RDKit not importable. See /mnt/project-files/adme/run1/run1_README.md")

if not INCHI_AVAILABLE:
    sys.exit("RDKit lacks InChI support; matching is by InChIKey so this cannot proceed.")

RDLogger.DisableLog("rdApp.*")

JAR_NAME = "BioTransformer3.0_20230525.jar"
# Recorded so a future run can prove it used the same artifact.
JAR_SHA256 = "c70cad913e9c08b90473a26bbb8bb2acf8c2d683c85f463463ef5a07cdb370c5"


# ------------------------------------------------------------ matching helpers
# Identical to run1/run2. Do not "improve" these in isolation: the three runs
# are only comparable while they share one routine.

def inchikey(smiles):
    if not smiles or not smiles.strip():
        return None
    m = Chem.MolFromSmiles(smiles.strip())
    if m is None:
        return None
    try:
        return MolToInchiKey(m)
    except Exception:
        return None


def skeleton(key):
    """First 14-character block only: ignores stereochemistry and protonation."""
    return key.split("-")[0] if key else None


# --------------------------------------------------------------- the generator

def enumerate_biotransformer(parent_smiles, jar_dir, steps=2, btype="allHuman",
                             timeout_s=900):
    """Return {inchikey: 1.0} for every product BioTransformer proposes.

    Returns the product bag INCLUDING the parent, matching run1's convention.
    Subtracting the parent would silently destroy the four parent-driven
    controls while leaving the real rows untouched (see run2_summary.md).
    """
    jar = os.path.join(jar_dir, JAR_NAME)
    if not os.path.isfile(jar):
        raise FileNotFoundError(f"BioTransformer jar not found at {jar}")

    with tempfile.TemporaryDirectory() as td:
        out_csv = os.path.join(td, "bt_out.csv")
        cmd = [
            "java", "-jar", JAR_NAME,
            "-k", "pred",
            "-b", btype,
            "-ismi", parent_smiles,
            "-ocsv", out_csv,
            "-s", str(steps),
        ]
        # BioTransformer resolves btkb/, supportfiles/ and config.json relative
        # to its own directory, so it must be invoked from there.
        proc = subprocess.run(cmd, cwd=jar_dir, capture_output=True,
                              text=True, timeout=timeout_s)

        if not os.path.isfile(out_csv):
            # An empty product set is a legitimate answer for some inputs, but
            # a missing file is a failure. Never record a failure as a zero.
            raise RuntimeError(
                f"BioTransformer produced no output file for {parent_smiles!r}. "
                f"exit={proc.returncode} stderr={proc.stderr[-500:]!r}"
            )

        bag = {}
        with open(out_csv, newline="", encoding="utf-8", errors="replace") as fh:
            rdr = csv.DictReader(fh)
            smi_col = None
            for name in (rdr.fieldnames or []):
                if name and "smiles" in name.strip().lower():
                    smi_col = name
                    break
            if smi_col is None:
                raise RuntimeError(
                    f"No SMILES column in BioTransformer output; "
                    f"columns were {rdr.fieldnames!r}"
                )
            for row in rdr:
                k = inchikey(row.get(smi_col))
                if k:
                    bag[k] = 1.0

    # The parent is part of the bag by convention; add it if the tool omitted it.
    pk = inchikey(parent_smiles)
    if pk:
        bag.setdefault(pk, 1.0)
    return bag


# --------------------------------------------------------------- sanity gate

def sanity_gate(jar_dir, steps, btype):
    """Refuse to report coverage unless a known-true case comes back true.

    Run 2 silently reported 38.9% instead of 72.2% because every SMIRKS was
    failing on implicit-hydrogen molecules, and the wrong number was plausible
    because it coincided with SyGMa's default. The lesson generalises: a
    coverage harness must prove itself on a case whose answer is known before
    any number it prints can be believed.

    Paracetamol -> NAPQI is that case. It is the textbook bioactivation and
    any human-metabolism tool that misses it is misconfigured, not informative.
    """
    paracetamol = "CC(=O)Nc1ccc(O)cc1"
    napqi = "CC(=O)N=C1C=CC(=O)C=C1"
    bag = enumerate_biotransformer(paracetamol, jar_dir, steps=steps, btype=btype)
    want_full = inchikey(napqi)
    want_skel = skeleton(want_full)
    have_skel = {skeleton(k) for k in bag}
    ok = want_skel in have_skel
    return ok, len(bag), want_full


# ------------------------------------------------------------------- main run

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--structures", required=True)
    ap.add_argument("--jar-dir", required=True)
    ap.add_argument("--steps", type=int, default=2)
    ap.add_argument("--btype", default="allHuman")
    ap.add_argument("--out", required=True)
    ap.add_argument("--skip-gate", action="store_true",
                    help="Record results without the paracetamol gate. The gate "
                         "exists because a plausible wrong number already "
                         "happened once; only skip it to debug.")
    args = ap.parse_args()

    if not args.skip_gate:
        print("Sanity gate: paracetamol -> NAPQI ...", flush=True)
        t0 = time.time()
        ok, bag_n, want = sanity_gate(args.jar_dir, args.steps, args.btype)
        print(f"  bag={bag_n} products, NAPQI({want}) present={ok} "
              f"[{time.time()-t0:.0f}s]")
        if not ok:
            sys.exit(
                "GATE FAILED. BioTransformer did not propose NAPQI from "
                "paracetamol, so the configuration is wrong and no coverage "
                "number from this run may be reported. Fix the invocation "
                "before rerunning."
            )

    with open(args.structures, newline="", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))

    out_rows = []
    for i, row in enumerate(rows, 1):
        name = row["drug_name"]
        parent = (row.get("parent_smiles") or "").strip()
        tox_smi = (row.get("toxic_species_smiles") or "").strip()
        rec = {"drug_name": name,
               "toxic_species_name": row.get("toxic_species_name", "")}

        tox_key = inchikey(tox_smi)
        if not parent or not tox_key:
            rec.update(status="missing_structure", bt_hit_full="",
                       bt_hit_skeleton="", bt_bag_size="", bt_note="")
            out_rows.append(rec)
            print(f"[{i}/{len(rows)}] {name}: missing structure, excluded")
            continue

        rec["status"] = "included"
        rec["toxic_inchikey"] = tox_key
        t0 = time.time()
        try:
            bag = enumerate_biotransformer(parent, args.jar_dir,
                                           steps=args.steps, btype=args.btype)
        except Exception as e:
            # An error is an error. It is never a miss.
            rec.update(bt_hit_full="error", bt_hit_skeleton="error",
                       bt_bag_size="", bt_note=str(e)[:300])
            out_rows.append(rec)
            print(f"[{i}/{len(rows)}] {name}: ERROR {e}")
            continue

        skels = {skeleton(k) for k in bag}
        rec["bt_hit_full"] = str(tox_key in bag)
        rec["bt_hit_skeleton"] = str(skeleton(tox_key) in skels)
        rec["bt_bag_size"] = len(bag)
        rec["bt_note"] = ""
        out_rows.append(rec)
        print(f"[{i}/{len(rows)}] {name}: hit={rec['bt_hit_skeleton']} "
              f"bag={len(bag)} [{time.time()-t0:.0f}s]", flush=True)

    cols = ["drug_name", "toxic_species_name", "status", "toxic_inchikey",
            "bt_hit_full", "bt_hit_skeleton", "bt_bag_size", "bt_note"]
    with open(args.out, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, extrasaction="ignore")
        w.writeheader()
        w.writerows(out_rows)

    denom = [r for r in out_rows if r.get("status") == "included"
             and r.get("bt_hit_skeleton") in ("True", "False")]
    errs = [r for r in out_rows if r.get("bt_hit_skeleton") == "error"]
    hits = sum(1 for r in denom if r["bt_hit_skeleton"] == "True")

    print(f"\nBioTransformer 3.0, -b {args.btype}, -s {args.steps}")
    print(f"  jar sha256 (expected): {JAR_SHA256}")
    print(f"  recall denominator:    {len(denom)}")
    if errs:
        print(f"  ERRORS (excluded, NOT counted as misses): {len(errs)} "
              f"-> {[r['drug_name'] for r in errs]}")
    if denom:
        print(f"  coverage (skeleton):   {hits}/{len(denom)} = "
              f"{hits/len(denom):.1%}")
        misses = [r["drug_name"] for r in denom if r["bt_hit_skeleton"] == "False"]
        print(f"  misses: {misses}")
        print("\n  The three residues to watch, from the submitted manuscript:")
        print("    methoxyflurane -> dichloroacetic acid")
        print("    leflunomide    -> teriflunomide")
        print("    benzene        -> benzene oxide")
    print(f"\n  Wrote {args.out}")


if __name__ == "__main__":
    main()
