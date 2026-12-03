#!/usr/bin/env python
"""Evidence log for the one BioTransformer result the manuscript reports.

The manuscript claims benzene oxide is recovered "at every step budget tested".
This re-runs that case at budgets 1, 2 and 3 and writes a log, so the claim
rests on a file rather than on recollection. It reports nothing else: no
coverage, no misses. See run3_summary.md for why misses are not reportable here.
"""
import csv, hashlib, io, os, subprocess, sys, tempfile, datetime

JAR_DIR = sys.argv[1]
JAR = "BioTransformer3.0_20230525.jar"
EXPECT_SHA = "c70cad913e9c08b90473a26bbb8bb2acf8c2d683c85f463463ef5a07cdb370c5"
OUT = sys.argv[2]

from rdkit import Chem, RDLogger
from rdkit.Chem.inchi import MolToInchiKey
RDLogger.DisableLog("rdApp.*")

def key(smi):
    m = Chem.MolFromSmiles(smi)
    return MolToInchiKey(m) if m else None

h = hashlib.sha256()
with open(os.path.join(JAR_DIR, JAR), "rb") as fh:
    for chunk in iter(lambda: fh.read(1 << 20), b""):
        h.update(chunk)
sha = h.hexdigest()

lines = []
w = lines.append
w("# BioTransformer 3.0 - benzene oxide verification log")
w("")
w(f"Run {datetime.datetime.now(datetime.timezone.utc).strftime('%Y-%m-%d %H:%M UTC')}.")
w("")
w(f"jar: `{JAR}`")
w(f"sha256 measured: `{sha}`")
w(f"sha256 expected: `{EXPECT_SHA}`")
w(f"checksum match: **{sha == EXPECT_SHA}**")
w("")
w("Target: benzene oxide, InChIKey `%s`." % key("C1=CC2OC2C=C1"))
w("Parent: benzene, SMILES `c1ccccc1`.")
w("")
w("Invocation per budget: `java -jar <jar> -k pred -b allHuman -ismi c1ccccc1 -ocsv <out> -s <n>`")
w("")
w("| step budget | products returned | benzene oxide present (full InChIKey) | exit code |")
w("|---|---|---|---|")

want_full = key("C1=CC2OC2C=C1")
detail = []
for steps in (1, 2, 3):
    with tempfile.TemporaryDirectory() as td:
        out = os.path.join(td, "o.csv")
        cmd = ["java", "-jar", JAR, "-k", "pred", "-b", "allHuman",
               "-ismi", "c1ccccc1", "-ocsv", out, "-s", str(steps)]
        p = subprocess.run(cmd, cwd=JAR_DIR, capture_output=True, text=True, timeout=900)
        keys, smis = set(), []
        if os.path.isfile(out):
            with io.open(out, newline="", encoding="utf-8", errors="replace") as fh:
                rdr = csv.DictReader(fh)
                col = next((c for c in (rdr.fieldnames or []) if c and "smiles" in c.lower()), None)
                for row in rdr:
                    s = (row.get(col) or "").strip()
                    k = key(s)
                    if k:
                        keys.add(k); smis.append((s, k))
        hit = want_full in keys
        w(f"| {steps} | {len(keys)} | **{hit}** | {p.returncode} |")
        detail.append((steps, smis))

w("")
w("## Every product returned, per budget")
for steps, smis in detail:
    w("")
    w(f"### -s {steps}")
    w("")
    for s, k in smis:
        mark = "  <-- benzene oxide" if k == want_full else ""
        w(f"- `{s}`  {k}{mark}")
w("")
w("## Note on the database error")
w("")
w("BioTransformer emits a MySQL connection error on every input in this environment; its")
w("public distribution ships no database folder. A database that will not connect cannot")
w("cause a product to appear, so a positive result here is sound. Absences are not, and none")
w("is reported from this tool. See `run3_summary.md`.")

io.open(OUT, "w", encoding="utf-8").write("\n".join(lines) + "\n")
print("\n".join(lines[:20]))
print(f"\nwrote {OUT}")
