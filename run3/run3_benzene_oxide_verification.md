# BioTransformer 3.0 - benzene oxide verification log

Run 2026-11-10 05:16 UTC.

jar: `BioTransformer3.0_20230525.jar`
sha256 measured: `c70cad913e9c08b90473a26bbb8bb2acf8c2d683c85f463463ef5a07cdb370c5`
sha256 expected: `c70cad913e9c08b90473a26bbb8bb2acf8c2d683c85f463463ef5a07cdb370c5`
checksum match: **True**

Target: benzene oxide, InChIKey `WDFZWSZNOFELJY-UHFFFAOYSA-N`.
Parent: benzene, SMILES `c1ccccc1`.

Invocation per budget: `java -jar <jar> -k pred -b allHuman -ismi c1ccccc1 -ocsv <out> -s <n>`

| step budget | products returned | benzene oxide present (full InChIKey) | exit code |
|---|---|---|---|
| 1 | 1 | **True** | 0 |
| 2 | 3 | **True** | 0 |
| 3 | 6 | **True** | 0 |

## Every product returned, per budget

### -s 1

- `C12C=CC=CC1O2`  WDFZWSZNOFELJY-UHFFFAOYSA-N  <-- benzene oxide

### -s 2

- `C12C=CC=CC1O2`  WDFZWSZNOFELJY-UHFFFAOYSA-N  <-- benzene oxide
- `C=1(C=CC=CC1O)O`  YCIMNLLNPGFGHC-UHFFFAOYSA-N
- `C1(C=CC=CC1SCC(NC(=O)CCC(N)C(=O)O)C(=O)NCC(=O)O)O`  YAQCSAUUNGJMDG-UHFFFAOYSA-N

### -s 3

- `C12C=CC=CC1O2`  WDFZWSZNOFELJY-UHFFFAOYSA-N  <-- benzene oxide
- `C=1(C=CC=CC1O)O`  YCIMNLLNPGFGHC-UHFFFAOYSA-N
- `C1(C=CC=CC1SCC(NC(=O)CCC(N)C(=O)O)C(=O)NCC(=O)O)O`  YAQCSAUUNGJMDG-UHFFFAOYSA-N
- `C=1(C=CC=CC1OC)O`  LHGVFZTZFXWLCP-UHFFFAOYSA-N
- `C=1(C=CC=CC1O)OC2OC(C(O)=O)C(C(C2O)O)O`  ICPYZFZFSLTYID-UHFFFAOYSA-N
- `C=1(C=CC=CC1O)OS(O)(=O)=O`  MZPWKJZDOCIALD-UHFFFAOYSA-N

## Note on the database error

BioTransformer emits a MySQL connection error on every input in this environment; its
public distribution ships no database folder. A database that will not connect cannot
cause a product to appear, so a positive result here is sound. Absences are not, and none
is reported from this tool. See `run3_summary.md`.
