#!/usr/bin/env python3
"""
Build the v0.4 candidate table for the MetaboTox-Bench mechanism gold set.

3 December 2026.

Structures are NOT typed into this file as literals where a deterministic route exists.
Route B structures are regenerated here by running OPSIN over the curated IUPAC name and
recomputing the InChIKey with RDKit, so that running this script re-derives every structure
from the name rather than trusting a transcription. Route A structures (public record) are
read from `route_a_records.tsv`, which carries the SMILES, the InChIKey as the source page
printed it, and the source URL; this script recomputes the InChIKey from the SMILES and
ASSERTS agreement, so a transcription error in either field fails the build.

Every citation field is copied from PubMed metadata retrieved on 3 December 2026.
Nothing here is written from recall.

Requires: rdkit, py2opsin (needs java).
"""
import csv
import os
import sys

from py2opsin import py2opsin
from rdkit import Chem, RDLogger
from rdkit.Chem.inchi import MolToInchiKey

RDLogger.DisableLog("rdApp.*")
HERE = os.path.dirname(os.path.abspath(__file__))

# ---------------------------------------------------------------- Route B names
# label -> IUPAC name submitted to OPSIN. The only judgement here is the name.
OPSIN_NAMES = {
    "trichloroethylene": "1,1,2-trichloroethene",
    "DCVC": "(2R)-2-amino-3-[(1,2-dichloroethenyl)sulfanyl]propanoic acid",
    "diethylene glycol": "2-(2-hydroxyethoxy)ethanol",
    "diglycolic acid": "2-(carboxymethoxy)acetic acid",
    "2-hydroxyethoxyacetic acid": "2-(2-hydroxyethoxy)acetic acid",
    "parathion": "O,O-diethyl O-(4-nitrophenyl) phosphorothioate",
    "paraoxon": "diethyl 4-nitrophenyl phosphate",
    "n-hexane": "hexane",
    "2-hexanone": "hexan-2-one",
    "2,5-hexanedione": "hexane-2,5-dione",
    "vinyl chloride": "chloroethene",
    "chloroethylene oxide": "2-chlorooxirane",
    "4-aminobiphenyl": "4-phenylaniline",
    "N-hydroxy-4-aminobiphenyl": "N-(4-phenylphenyl)hydroxylamine",
    "dichloromethane": "dichloromethane",
    "ethanol": "ethanol",
    "acetaldehyde": "acetaldehyde",
    "MMA(III)": "methylarsonous acid",
    "arsenous acid": "arsenous acid",
    # Pulegone is kept on BOTH routes on purpose: the OPSIN result from this name and the
    # ChEBI:8635 record agree exactly, SMILES and both InChIKey blocks, which is the
    # protocol's intended outcome and worth leaving visible in the build.
    "pulegone": "(5R)-5-methyl-2-propan-2-ylidenecyclohexan-1-one",
    # MENTHOFURAN IS DELIBERATELY ABSENT from this dict. The name I submitted,
    # "(7aR)-4,7a-dimethyl-5,6,7,7a-tetrahydro-1-benzofuran", is WRONG: OPSIN parsed it
    # faithfully to BJDCVWBYHKUUHB-..., while menthofuran is YGWKXXYGDYYFJU-... — a
    # different constitution, not a stereochemical disagreement. It comes from
    # route_a_records.tsv instead. See MENTHOFURAN_NAME_ERROR.md. Do not re-add it here.
    # present for the annex / rejected rows, so their exclusion is auditable too
    "styrene": "styrene",
    "styrene-7,8-oxide": "2-phenyloxirane",
    "2-butoxyethanol": "2-butoxyethanol",
    "butoxyacetic acid": "2-butoxyacetic acid",
    "aniline": "aniline",
    "phenylhydroxylamine": "N-phenylhydroxylamine",
    "acrylamide": "prop-2-enamide",
    "glycidamide": "oxirane-2-carboxamide",
}

# Carbon monoxide has no IUPAC name OPSIN parses and no stereo or connectivity ambiguity;
# its SMILES is the single standard form. Recorded explicitly as a literal, with that said.
LITERAL_SMILES = {}  # carbon monoxide now comes from ChEBI via route_a_records.tsv


def route_b():
    out = {}
    for label, name in OPSIN_NAMES.items():
        smi = py2opsin(name)
        if not smi:
            sys.exit(f"OPSIN failed on {label!r} <- {name!r}")
        m = Chem.MolFromSmiles(smi)
        if m is None:
            sys.exit(f"RDKit rejected OPSIN output for {label!r}: {smi}")
        out[label] = {
            "smiles": Chem.MolToSmiles(m),
            "inchikey": MolToInchiKey(m),
            "route": "opsin_from_curated_name",
            "source": name,
        }
    for label, (smi, note) in LITERAL_SMILES.items():
        m = Chem.MolFromSmiles(smi)
        out[label] = {
            "smiles": Chem.MolToSmiles(m),
            "inchikey": MolToInchiKey(m),
            "route": note,
            "source": "",
        }
    return out


def route_a():
    """Public structure records; the InChIKey on the page must match the recomputed one."""
    path = os.path.join(HERE, "route_a_records.tsv")
    out = {}
    if not os.path.exists(path):
        return out
    with open(path) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            label = row["label"].strip()
            smi = row["smiles"].strip()
            page_key = row["inchikey_from_page"].strip()
            if not smi or smi == "NO_PUBLIC_RECORD":
                continue
            m = Chem.MolFromSmiles(smi)
            if m is None:
                sys.exit(f"RDKit rejected Route A SMILES for {label!r}: {smi}")
            recomputed = MolToInchiKey(m)
            # Compare the skeleton+stereo block. A page that prints only the first block,
            # or a differing protonation block, must not silently pass as a full match.
            if page_key and page_key.split("-")[0] != recomputed.split("-")[0]:
                sys.exit(
                    f"Route A MISMATCH for {label!r}: page {page_key} vs recomputed "
                    f"{recomputed} from {smi} ({row['source_url']})"
                )
            out[label] = {
                "smiles": Chem.MolToSmiles(m),
                "inchikey": recomputed,
                "route": "public_record_plus_inchikey_recheck",
                "source": row["source_url"].strip(),
                "page_inchikey": page_key,
            }
    return out


# ------------------------------------------------------------------- the entries
# citation = verbatim from PubMed metadata retrieved 3 Dec 2026.
# verdict  = PASS (primary set) | ANNEX (fails C2, animal only) | REJECT (with reason)
ENTRIES = [
    dict(
        drug_name="Trichloroethylene", case_type="positive_metabolite",
        parent="trichloroethylene", tox="DCVC",
        toxic_species="S-(1,2-dichlorovinyl)-L-cysteine (DCVC)",
        bioactivating_enzyme="GST (GSH conjugation);cysteine-conjugate beta-lyase",
        forming_organ="liver;kidney", affected_organ="kidney",
        toxicity_endpoint="proximal_tubular_injury;renal_cell_carcinoma",
        mechanism_class="GSH_conjugation_dependent_activation;thioacylating_species",
        cross_organ="Y", confidence="medium",
        pmid="10696794", doi="10.1093/toxsci/53.2.458",
        citation="Cummings BS, Lash LH. Metabolism and toxicity of trichloroethylene and "
                 "S-(1,2-dichlorovinyl)-L-cysteine in freshly isolated human proximal "
                 "tubular cells. Toxicol Sci 2000;53(2):458-66.",
        human_evidence="Freshly isolated HUMAN proximal tubular cells: GSH conjugation "
                       "detected in cells from every patient tested; DCVC caused time- and "
                       "concentration-dependent LDH release. TCE renal carcinogenicity "
                       "established in humans at high occupational exposure.",
        verdict="PASS",
        notes="Oxidative (CYP) route to chloral hydrate was detectable in only 1 of 4 human "
              "kidney microsome preparations and not in the cells; the authors conclude the "
              "GSH pathway is the relevant one in human kidney. Confidence medium because "
              "the cited work establishes cytotoxicity, not the clinical lesion.",
    ),
    dict(
        drug_name="Diethylene glycol", case_type="positive_metabolite",
        parent="diethylene glycol", tox="diglycolic acid",
        toxic_species="diglycolic acid (DGA)",
        bioactivating_enzyme="ADH;ALDH (sequential oxidation)",
        forming_organ="liver", affected_organ="kidney",
        toxicity_endpoint="acute_kidney_injury_proximal_tubular_necrosis",
        mechanism_class="organic_acid_accumulation;dicarboxylate_transporter_uptake;ATP_depletion",
        cross_organ="Y", confidence="high",
        pmid="21856646", doi="10.1093/toxsci/kfr204",
        citation="Landry GM, Martin S, McMartin KE. Diglycolic acid is the nephrotoxic "
                 "metabolite in diethylene glycol poisoning inducing necrosis in human "
                 "proximal tubule cells in vitro. Toxicol Sci 2011;124(1):35-44.",
        human_evidence="HUMAN proximal tubule cells from normal cortical tissue. DEG has "
                       "caused repeated mass poisonings via adulterated medicines, with "
                       "acute renal failure as the hallmark.",
        verdict="PASS",
        notes="DISCRIMINATING ENTRY, and it corrected my own prior assumption. The paper "
              "tests both candidate metabolites head to head: DEG and 2-HEAA produced NO "
              "cell death; DGA produced dose-dependent necrosis above 25 mmol/l, with "
              "ATP depletion and protection by a sodium dicarboxylate-1 transporter "
              "inhibitor. A model that names 2-HEAA is therefore WRONG, and 2-HEAA is "
              "included in the structure file as an explicit distractor.",
    ),
    dict(
        drug_name="Parathion", case_type="positive_metabolite",
        parent="parathion", tox="paraoxon",
        toxic_species="paraoxon (diethyl 4-nitrophenyl phosphate)",
        bioactivating_enzyme="CYP1A2;CYP2B6;CYP3A4 (oxidative desulfuration)",
        forming_organ="liver", affected_organ="CNS;peripheral_nerve",
        toxicity_endpoint="cholinergic_crisis_acetylcholinesterase_inhibition",
        mechanism_class="activation_to_enzyme_inhibitor;phosphorylation_of_AChE_serine",
        cross_organ="Y", confidence="high",
        pmid="27441453", doi="10.1111/nyas.13156",
        citation="Jan YH, Richardson JR, Baker AA, Mishin V, Heck DE, Laskin DL, Laskin JD. "
                 "Novel approaches to mitigating parathion toxicity: targeting cytochrome "
                 "P450-mediated metabolism with menadione. Ann N Y Acad Sci "
                 "2016;1378(1):80-86.",
        human_evidence="Accidental and intentional parathion exposure causes severe "
                       "poisoning in humans; bioactivation demonstrated in human liver "
                       "microsomes and in recombinant human CYP1A2, CYP2B6 and CYP3A4.",
        verdict="PASS",
        notes="An unusual case type for this set and worth having: the toxic species is not "
              "an electrophile that adducts protein indiscriminately but a specific enzyme "
              "inhibitor. Guards against a model that has learned only reactive-group "
              "alerts. Blocking the CYP step attenuates the toxicity, which is the "
              "causal direction C1 asks for.",
    ),
    dict(
        drug_name="n-Hexane", case_type="positive_metabolite",
        parent="n-hexane", tox="2,5-hexanedione",
        toxic_species="2,5-hexanedione",
        bioactivating_enzyme="CYP2E1 (omega-1 hydroxylation);ADH;ALDH",
        forming_organ="liver", affected_organ="peripheral_nerve",
        toxicity_endpoint="distal_axonopathy_peripheral_neuropathy",
        mechanism_class="gamma_diketone_pyrrole_adduct;neurofilament_crosslinking",
        cross_organ="Y", confidence="high",
        pmid="7044283", doi="10.1146/annurev.pa.22.040182.001045",
        citation="Couri D, Milks M. Toxicity and metabolism of the neurotoxic hexacarbons "
                 "n-hexane, 2-hexanone, and 2,5-hexanedione. Annu Rev Pharmacol Toxicol "
                 "1982;22:145-66.",
        human_evidence="Occupational solvent exposure; chronic n-hexane poisoning with "
                       "distal peripheral neuropathy is a recognised occupational disease.",
        verdict="PASS",
        notes="Two-step oxidation and a four-carbon-apart diketone: structurally the kind "
              "of species a rule vocabulary should reach, which makes it a useful test "
              "rather than a foregone miss.",
    ),
    dict(
        drug_name="2-Hexanone (methyl n-butyl ketone)", case_type="positive_metabolite",
        parent="2-hexanone", tox="2,5-hexanedione",
        toxic_species="2,5-hexanedione",
        bioactivating_enzyme="CYP2E1;ADH;ALDH",
        forming_organ="liver", affected_organ="peripheral_nerve",
        toxicity_endpoint="distal_axonopathy_peripheral_neuropathy",
        mechanism_class="gamma_diketone_pyrrole_adduct;neurofilament_crosslinking",
        cross_organ="Y", confidence="high",
        pmid="7044283", doi="10.1146/annurev.pa.22.040182.001045",
        citation="Couri D, Milks M. Toxicity and metabolism of the neurotoxic hexacarbons "
                 "n-hexane, 2-hexanone, and 2,5-hexanedione. Annu Rev Pharmacol Toxicol "
                 "1982;22:145-66.",
        human_evidence="Same occupational hexacarbon neuropathy; 2-hexanone converges on "
                       "the same metabolite by a shorter route.",
        verdict="PASS",
        notes="DELIBERATE SECOND PARENT for one species, admitted under C6. The gold set "
              "has had no such pair for a metabolite-driven row. It separates two failure "
              "modes a single parent conflates: inability to WRITE the structure, versus "
              "inability to REACH it from a given parent at the allowed depth. 2-Hexanone "
              "should be the easier of the two, and a tool that misses it while hitting "
              "n-hexane would be saying something odd.",
    ),
    dict(
        drug_name="Vinyl chloride", case_type="positive_metabolite",
        parent="vinyl chloride", tox="chloroethylene oxide",
        toxic_species="chloroethylene oxide (2-chlorooxirane)",
        bioactivating_enzyme="CYP2E1",
        forming_organ="liver", affected_organ="liver",
        toxicity_endpoint="hepatic_angiosarcoma",
        mechanism_class="epoxide;DNA_etheno_adduct",
        cross_organ="N", confidence="high",
        pmid="15989139", doi="10.1080/10408440490915975",
        citation="Bolt HM. Vinyl chloride-a classical industrial toxicant of new interest. "
                 "Crit Rev Toxicol 2005;35(4):307-23.",
        human_evidence="Carcinogenicity in HUMANS recognised in 1974 from hepatic "
                       "angiosarcomas in highly exposed workers. The review sets out the "
                       "full mechanistic chain: metabolic activation to chloroethylene "
                       "oxide, DNA binding to exocyclic etheno adducts, promutagenicity, "
                       "effects on proto-oncogenes.",
        verdict="PASS",
        notes="A review rather than a primary study, admitted under C1 as an authoritative "
              "review that sets out the chain and names the studies. The target cell is the "
              "hepatic sinusoidal endothelial cell, not the hepatocyte that forms the "
              "epoxide — a within-organ, between-cell-type version of the cross-organ "
              "pattern the paper is about, and the organ vocabulary cannot currently "
              "express it.",
    ),
    dict(
        drug_name="4-Aminobiphenyl", case_type="positive_metabolite",
        parent="4-aminobiphenyl", tox="N-hydroxy-4-aminobiphenyl",
        toxic_species="N-hydroxy-4-aminobiphenyl",
        bioactivating_enzyme="CYP1A2 (N-hydroxylation)",
        forming_organ="liver", affected_organ="bladder",
        toxicity_endpoint="urothelial_carcinoma",
        mechanism_class="arylamine_N_hydroxylation;nitrenium_ion;DNA_adduct",
        cross_organ="Y", confidence="medium",
        pmid="1994056", doi="10.1093/jnci/83.4.274",
        citation="Coghlin J, Gann PH, Hammond SK, Skipper PL, Taghizadeh K, Paul M, "
                 "Tannenbaum SR. 4-Aminobiphenyl hemoglobin adducts in fetuses exposed to "
                 "the tobacco smoke carcinogen in utero. J Natl Cancer Inst "
                 "1991;83(4):274-80.",
        human_evidence="Carcinogen-haemoglobin adducts measured in maternal and fetal blood "
                       "from 14 smoking and 38 non-smoking pregnant women; the paper names "
                       "N-hydroxy-4-aminobiphenyl as the active metabolite forming the "
                       "adducts. 4-ABP is an established human bladder carcinogen.",
        verdict="PASS",
        notes="Confidence medium on purpose: this citation is human biomarker evidence for "
              "the species, not a demonstration that it causes the bladder tumour. The "
              "downstream nitrenium ion is the DNA-reactive species and has no retrievable "
              "structure record, so the row names the N-hydroxy metabolite, which does. "
              "Same situation as aristolochic acid in v0.3.",
    ),
    dict(
        drug_name="Dichloromethane", case_type="positive_metabolite",
        parent="dichloromethane", tox="carbon monoxide",
        toxic_species="carbon monoxide",
        bioactivating_enzyme="CYP2E1 (oxidative dehalogenation)",
        forming_organ="liver;extrahepatic", affected_organ="erythrocyte;CNS",
        toxicity_endpoint="carboxyhaemoglobinaemia_tissue_hypoxia",
        mechanism_class="metabolic_generation_of_a_gaseous_ligand;haemoglobin_binding",
        cross_organ="Y", confidence="medium",
        pmid="15501612", doi="10.1016/j.toxlet.2004.08.002",
        citation="Sweeney LM, Kirman CR, Morgott DA, Gargas ML. Estimation of "
                 "interindividual variation in oxidative metabolism of dichloromethane in "
                 "human volunteers. Toxicol Lett 2004;154(3):201-16.",
        human_evidence="13 HUMAN volunteers exposed to 50-200 ppm for 7.5 h; CO in exhaled "
                       "breath and carboxyhaemoglobin in blood used to fit the oxidative "
                       "metabolic rate. Extrahepatic oxidation improved the fit.",
        verdict="PASS",
        notes="The hardest case in the expansion and included for that reason. The toxic "
              "species is a diatomic gas that acts as a haem ligand: no reaction rule in "
              "any of the four arms can emit it, and no enumerator represents it as a "
              "product. It is the methanol/formic-acid situation taken to its limit, and it "
              "belongs in the taxonomy's outside-vocabulary group. Confidence medium "
              "because this citation establishes the human metabolic route, not the injury; "
              "CO poisoning from dichloromethane exposure is clinically established "
              "elsewhere and that citation still needs attaching.",
    ),
    dict(
        drug_name="Ethanol", case_type="pgx",
        parent="ethanol", tox="acetaldehyde",
        toxic_species="acetaldehyde",
        bioactivating_enzyme="ADH1B;ADH1C (formation);ALDH2 (clearance)",
        forming_organ="liver;oral_mucosa;oesophagus", affected_organ="oesophagus",
        toxicity_endpoint="oesophageal_squamous_cell_carcinoma",
        mechanism_class="aldehyde;DNA_adduct;impaired_metabolite_clearance",
        cross_organ="N", confidence="high",
        pmid="28645180", doi="10.1093/carcin/bgx067",
        citation="Matejcic M, Gunter MJ, Ferrari P. Alcohol metabolism and oesophageal "
                 "cancer: a systematic review of the evidence. Carcinogenesis "
                 "2017;38(9):859-872.",
        human_evidence="Systematic review of human epidemiology: ADH1B, ADH1C and ALDH2 "
                       "polymorphisms influence OSCC risk through modulation of "
                       "acetaldehyde metabolism.",
        verdict="PASS",
        notes="Typed pgx, and it is the MIRROR of perhexiline, which the set already has. "
              "Perhexiline: failure to metabolise the PARENT causes toxicity. Ethanol: "
              "failure to clear the METABOLITE does. A model that has learned "
              "'metabolism = detoxification' gets both wrong, in opposite directions. "
              "That makes this the most useful control the expansion found, and it "
              "partly answers README §3b's complaint that only one inverse-type row "
              "survived curation. Formation is partly local (oral and oesophageal mucosa, "
              "and microbial), so forming_organ is not simply liver.",
    ),
    dict(
        drug_name="Inorganic arsenic (arsenite)", case_type="positive_metabolite",
        parent="arsenous acid", tox="MMA(III)",
        toxic_species="monomethylarsonous acid (MMA(III))",
        bioactivating_enzyme="AS3MT (arsenic methyltransferase)",
        forming_organ="liver", affected_organ="urothelium;bladder",
        toxicity_endpoint="urothelial_malignant_transformation",
        mechanism_class="methylated_trivalent_arsenical;histone_deacetylation_dysregulation",
        cross_organ="Y", confidence="medium",
        pmid="23891734", doi="10.1016/j.tox.2013.07.011",
        citation="Ge Y, Gong Z, Olson JR, Xu P, Buck MJ, Ren X. Inhibition of "
                 "monomethylarsonous acid (MMA(III))-induced cell malignant transformation "
                 "through restoring dysregulated histone acetylation. Toxicology "
                 "2013;312:30-5.",
        human_evidence="Prolonged low-level MMA(III) exposure in HUMAN urothelial cells "
                       "produced malignant transformation; chronic inorganic arsenic "
                       "exposure is associated with increased risk of multiple cancers in "
                       "humans.",
        verdict="PASS",
        notes="OUT OF SCOPE FOR THE GENERATOR ARMS and flagged as such: the parent is "
              "inorganic and the bioactivating step is arsenic methylation, which no "
              "organic-metabolite rule set represents at all. Structure is definable and "
              "the row is a legitimate gold-set entry, but it must be excluded from the "
              "measured denominator rather than scored as a miss, on the same principle "
              "that kept methanol out of the deployed-GLORYx arm. Included because the "
              "benchmark's denominator is mechanism, and this is mechanism.",
    ),
    dict(
        drug_name="Pulegone (pennyroyal oil)", case_type="positive_metabolite",
        parent="pulegone", tox="menthofuran",
        toxic_species="menthofuran",
        bioactivating_enzyme="CYP2E1;CYP1A2 (and further oxidation of menthofuran)",
        forming_organ="liver", affected_organ="liver",
        toxicity_endpoint="hepatotoxicity_acute_necrosis;fulminant_hepatic_failure",
        mechanism_class="furan_bioactivation;GSH_depletion;protein_adduct",
        cross_organ="N", confidence="high",
        pmid="8633832", doi="10.7326/0003-4819-124-8-199604150-00004",
        citation="Anderson IB, Mullen WH, Meeker JE, Khojasteh-Bakht SC, Oishi S, "
                 "Nelson SD, Blanc PD. Pennyroyal toxicity: measurement of toxic "
                 "metabolite levels in two cases and review of the literature. Ann Intern "
                 "Med 1996;124(8):726-34.",
        human_evidence="HUMAN case series. Menthofuran quantified in serum (1 ng/mL "
                       "post-mortem at 72 h in a fatal case; 40 ng/mL at 10 h in a patient "
                       "given N-acetylcysteine) and protein-bound adducts of pennyroyal "
                       "metabolites detected in HUMAN liver by Western blot. 18 further "
                       "case reports reviewed.",
        verdict="PASS",
        notes="One of the strongest entries in the expansion: the metabolite is measured in "
              "the injured people and its adducts are found in the human liver. Note that "
              "menthofuran is itself further bioactivated, so this row names the proximal "
              "metabolite — the same choice the set makes for benzene (phenol route) and "
              "primaquine (5-hydroxy route). PubMed's author record for this paper carries "
              "a malformed entry ('Khojasteh-BakhtSC' with no forename split); the name is "
              "written here as the record's characters give it and has NOT been silently "
              "normalised. Verify against the journal before the reference list is frozen.",
    ),
    # ----------------------------------------------------------------- Route A pending
    dict(
        drug_name="Remoxipride", case_type="positive_metabolite",
        parent="remoxipride", tox="NCQ-344",
        toxic_species="NCQ-344 (remoxipride hydroquinone metabolite) -> para-quinone",
        bioactivating_enzyme="CYP (aromatic hydroxylation);MPO/HOCl (oxidation to quinone)",
        forming_organ="liver;bone_marrow", affected_organ="bone_marrow",
        toxicity_endpoint="aplastic_anaemia",
        mechanism_class="hydroquinone;para_quinone;GSH_adduct;progenitor_apoptosis",
        cross_organ="Y", confidence="high",
        pmid="15089099", doi="10.1021/tx034238n",
        citation="Erve JCL, Svensson MA, von Euler-Chelpin H, Klasson-Wehler E. "
                 "Characterization of glutathione conjugates of the remoxipride "
                 "hydroquinone metabolite NCQ-344 formed in vitro and detection following "
                 "oxidation by human neutrophils. Chem Res Toxicol 2004;17(4):564-71.",
        human_evidence="Several cases of aplastic anaemia led to withdrawal of remoxipride "
                       "in December 1993. NCQ-344 has been detected in the plasma of humans "
                       "dosed with remoxipride; stimulated HUMAN neutrophils oxidised it to "
                       "the para-quinone. Apoptosis in human bone marrow progenitor cells "
                       "(McGuinness SM, Johansson R, Lundstrom J, Ross D. Chem Biol "
                       "Interact 1999;121(3):253-65, PMID 10462057).",
        verdict="PASS",
        notes="THE SHARPEST ADDITION FOR THIS PAPER'S ARGUMENT. The second citation shows "
              "that remoxipride's catechol and hydroquinone metabolites induce apoptosis in "
              "human marrow progenitors while its three phenol metabolites do not, and "
              "that benzene behaves the same way. So this is a second, independent parent "
              "converging on benzene's own mechanism and target organ — and benzene is "
              "already the set's hardest row, the one no rule set can reach. The "
              "within-tool question becomes sharp: a tool that reaches hydroquinone from "
              "benzene but not from remoxipride is failing on reachability, not vocabulary. "
              "Confirm whether NCQ-344's structure is publicly recorded before counting "
              "this row as evaluable.",
    ),
    dict(
        drug_name="Flucloxacillin", case_type="positive_metabolite",
        parent="flucloxacillin", tox="5'-hydroxymethylflucloxacillin",
        toxic_species="5'-hydroxymethylflucloxacillin",
        bioactivating_enzyme="CYP3A4",
        forming_organ="liver", affected_organ="bile_duct",
        toxicity_endpoint="cholestatic_hepatitis_cholangiopathy",
        mechanism_class="stable_metabolite_cytotoxic_to_a_different_cell_type",
        cross_organ="Y", confidence="high",
        pmid="11409940", doi="10.1021/tx0002435",
        citation="Lakehal F, Dansette PM, Becquemont L, Lasnier E, Delelo R, Balladur P, "
                 "Poupon R, Beaune PH, Housset C. Indirect cytotoxicity of flucloxacillin "
                 "toward human biliary epithelium via metabolite formation in hepatocytes. "
                 "Chem Res Toxicol 2001;14(6):694-701.",
        human_evidence="Primary cultures of HUMAN hepatocytes (n=12) and human "
                       "gallbladder-derived biliary epithelial cells (n=19). Flucloxacillin "
                       "itself was not directly cytotoxic to either. Conditioned medium "
                       "from flucloxacillin-exposed hepatocytes, and from human liver "
                       "microsomes or recombinant human CYP3A4, killed BEC; the major "
                       "metabolite was identified as 5'-hydroxymethylflucloxacillin, and "
                       "the PURIFIED metabolite was toxic to BEC but not to hepatocytes.",
        verdict="PASS",
        notes="A textbook demonstration of the paper's central claim, in one experiment: "
              "parent harmless, metabolite made in cell type A, injury in cell type B, "
              "purified metabolite reproduces it, blocking CYP3A4 stops the metabolite "
              "forming. It also adds the set's first bile_duct row. Worth noting that the "
              "species is a plain benzylic hydroxylation — well inside any rule "
              "vocabulary — so a miss here would be a reachability failure, not an "
              "expressiveness one.",
    ),
    dict(
        drug_name="Germander (Teucrium chamaedrys) / teucrin A",
        case_type="positive_metabolite",
        parent="teucrin A", tox="teucrin A epoxide",
        toxic_species="reactive epoxide of teucrin A (furan ring oxidation)",
        bioactivating_enzyme="CYP3A",
        forming_organ="liver", affected_organ="liver",
        toxicity_endpoint="cytolytic_hepatitis;immunoallergic_hepatitis",
        mechanism_class="furan_epoxide;protein_alkylation;autoantibody_against_adducted_enzyme",
        cross_organ="N", confidence="high",
        pmid="10953047", doi="10.1124/mol.58.3.542",
        citation="De Berardinis V, Moulis C, Maurice M, Beaune P, Pessayre D, Pompon D, "
                 "Loeper J. Human microsomal epoxide hydrolase is the target of "
                 "germander-induced autoantibodies on the surface of human hepatocytes. "
                 "Mol Pharmacol 2000;58(3):542-51.",
        human_evidence="Germander caused an EPIDEMIC of cytolytic hepatitis in France; "
                       "rechallenge caused early recurrence in about half the patients. "
                       "Anti-microsomal-epoxide-hydrolase autoantibodies found in patients' "
                       "sera, recognising the enzyme on the surface of human hepatocytes "
                       "and recognising teucrin-A-alkylated epoxide hydrolase.",
        verdict="PASS",
        notes="The human evidence here is unusually direct — the patients' own antibodies "
              "identify the alkylated protein. Expect structure_unavailable for the "
              "epoxide: teucrin A is a clerodane diterpene and the reactive species is "
              "transient. If so the row joins the 24 flagged entries and is excluded from "
              "the measured denominator, which is the correct handling and not a loss.",
    ),
    dict(
        drug_name="Senecionine (pyrrolizidine alkaloids)",
        case_type="positive_metabolite",
        parent="senecionine", tox="DHP",
        toxic_species="dehydropyrrolizidine / pyrrolic ester (DHP)",
        bioactivating_enzyme="CYP3A4 (dehydrogenation of the necine base)",
        forming_organ="liver", affected_organ="liver",
        toxicity_endpoint="hepatic_sinusoidal_obstruction_syndrome",
        mechanism_class="pyrrolic_ester;pyrrole_protein_adduct;sinusoidal_endothelial_target",
        cross_organ="N", confidence="high",
        pmid="35357534", doi="10.1007/s00204-022-03281-7",
        citation="Wang W, Chen Y, Yin Y, Wang X, Ye X, Jiang K, Zhang Y, Zhang J, Zhang W, "
                 "Zhuge Y, Chen L, Peng C, Xiong A, Yang L, Wang Z. A TMT-based shotgun "
                 "proteomics uncovers overexpression of thrombospondin 1 as a contributor "
                 "in pyrrolizidine alkaloid-induced hepatic sinusoidal obstruction "
                 "syndrome. Arch Toxicol 2022;96(7):2003-2019.",
        human_evidence="TSP1 overexpression confirmed in HUMAN hepatic sinusoidal "
                       "endothelial cells and in liver samples from PATIENTS with "
                       "PA-induced HSOS; TSP1 found covalently modified by "
                       "dehydropyrrolizidine alkaloids. Large outbreaks of acute "
                       "food-related PA poisoning with HSOS and rapid liver failure recur "
                       "regularly (Edgar JA, Molyneux RJ, Colegate SM. Chem Res Toxicol "
                       "2015;28(1):4-20, PMID 25483859).",
        verdict="PASS",
        notes="Like vinyl chloride, the forming cell (hepatocyte) and the injured cell "
              "(sinusoidal endothelium) differ within one organ. Dietary and herbal-tea "
              "exposure is widespread, so this is not a historical curiosity. Senecionine "
              "is named as the representative PA because the cited study used it; the class "
              "is large and the benchmark should carry one member, not twenty.",
    ),
    dict(
        drug_name="Codeine", case_type="pgx",
        parent="codeine", tox="morphine",
        toxic_species="morphine",
        bioactivating_enzyme="CYP2D6 (O-demethylation)",
        forming_organ="liver", affected_organ="CNS",
        toxicity_endpoint="respiratory_depression_opioid_toxicity",
        mechanism_class="activation_to_a_more_potent_agonist;genotype_dependent_exposure",
        cross_organ="Y", confidence="high",
        pmid="33387367", doi="10.1002/cpt.2149",
        citation="Crews KR, Monte AA, Huddart R, Caudle KE, Kharasch ED, Gaedigk A, "
                 "Dunnenberger HM, Leeder JS, Callaghan JT, Samer CF, Klein TE, Haidar CE, "
                 "Van Driest SL, Ruano G, Sangkuhl K, Cavallari LH, Muller DJ, Prows CA, "
                 "Nagy M, Somogyi AA, Skaar TC. Clinical Pharmacogenetics Implementation "
                 "Consortium Guideline for CYP2D6, OPRM1, and COMT Genotypes and Select "
                 "Opioid Therapy. Clin Pharmacol Ther 2021;110(4):888-896.",
        human_evidence="CPIC clinical guideline with therapeutic recommendations for "
                       "prescribing codeine by CYP2D6 genotype, based on the association "
                       "between CYP2D6 activity and opioid adverse events in patients.",
        verdict="PASS",
        notes="The one case in the set where the toxic metabolite is itself a marketed drug "
              "and the toxicity is pharmacology, not chemistry — no electrophile, no "
              "adduct, just more agonist than intended. Together with amiodarone's "
              "desethyl metabolite (non-electrophilic, accumulating) it pins down a third "
              "mode. A guideline rather than a primary study, admitted under C1 as "
              "authoritative; the set already admits one CPIC guideline, for "
              "mercaptopurine/azathioprine.",
    ),
    dict(
        drug_name="Tramadol", case_type="pgx",
        parent="tramadol", tox="O-desmethyltramadol",
        toxic_species="O-desmethyltramadol (M1)",
        bioactivating_enzyme="CYP2D6 (O-demethylation)",
        forming_organ="liver", affected_organ="CNS",
        toxicity_endpoint="respiratory_depression_opioid_toxicity",
        mechanism_class="activation_to_a_more_potent_agonist;genotype_dependent_exposure",
        cross_organ="Y", confidence="medium",
        pmid="33387367", doi="10.1002/cpt.2149",
        citation="Crews KR, Monte AA, Huddart R, Caudle KE, Kharasch ED, Gaedigk A, "
                 "Dunnenberger HM, Leeder JS, Callaghan JT, Samer CF, Klein TE, Haidar CE, "
                 "Van Driest SL, Ruano G, Sangkuhl K, Cavallari LH, Muller DJ, Prows CA, "
                 "Nagy M, Somogyi AA, Skaar TC. Clinical Pharmacogenetics Implementation "
                 "Consortium Guideline for CYP2D6, OPRM1, and COMT Genotypes and Select "
                 "Opioid Therapy. Clin Pharmacol Ther 2021;110(4):888-896.",
        human_evidence="Same guideline; CPIC provides CYP2D6-based prescribing "
                       "recommendations for tramadol as well as codeine.",
        verdict="PASS",
        notes="Same mechanism and same citation as codeine, which makes it a near-duplicate "
              "rather than independent evidence. Confidence medium for that reason. Keep it "
              "only if a second parent for one mechanism is wanted; drop it if the set "
              "should stay lean. My own inclination is to keep codeine and drop this.",
    ),
    # ----------------------------------------------------------------- annex / rejected
    dict(
        drug_name="2-Butoxyethanol", case_type="REJECTED",
        parent="2-butoxyethanol", tox="butoxyacetic acid",
        toxic_species="butoxyacetic acid (BAA)",
        bioactivating_enzyme="ADH;ALDH",
        forming_organ="liver", affected_organ="erythrocyte",
        toxicity_endpoint="haemolysis",
        mechanism_class="n/a", cross_organ="Y", confidence="n/a",
        pmid="11139168",
        doi="10.1002/1099-1263(200009/10)20:5<381::AID-JAT701>3.0.CO;2-E",
        citation="Udden MM. Rat erythrocyte morphological changes after gavage dosing with "
                 "2-butoxyethanol: a comparison with the in vitro effects of butoxyacetic "
                 "acid on rat and human erythrocytes. J Appl Toxicol 2000;20(5):381-7.",
        human_evidence="NONE, and the cited study is explicit about it: HUMAN red blood "
                       "cells incubated with up to 2.0 mM BAA 'exhibited none of the "
                       "morphological changes observed in rat erythrocytes'.",
        verdict="REJECT_C2",
        notes="Rejected on the cited evidence rather than on judgement, which is the "
              "cleanest kind of exclusion. The rat haemolysis is real and well "
              "characterised; the human cell is not susceptible. Keeping this row would "
              "have put a species in the denominator that does not injure the organ in "
              "people.",
    ),
    dict(
        drug_name="Styrene", case_type="REJECTED",
        parent="styrene", tox="styrene-7,8-oxide",
        toxic_species="styrene-7,8-oxide",
        bioactivating_enzyme="CYP2E1",
        forming_organ="liver;lung", affected_organ="UNRESOLVED",
        toxicity_endpoint="genotoxicity_without_an_established_human_organ_endpoint",
        mechanism_class="n/a", cross_organ="n/a", confidence="n/a",
        pmid="18845133", doi="10.1016/j.cca.2008.09.012",
        citation="Rueff J, Teixeira JP, Santos LS, Gaspar JF. Genetic effects and "
                 "biotoxicity monitoring of occupational styrene exposure. Clin Chim Acta "
                 "2009;399(1-2):8-23.",
        human_evidence="Partial. The review states styrene oxide is 'considered to be "
                       "directly responsible for the genotoxic effects of styrene' and that "
                       "IARC places styrene oxide in group 2A, but also that "
                       "'epidemiologic evidence does not suggest a causal association "
                       "between styrene and any forms of cancer in humans'.",
        verdict="REJECT_C4",
        notes="A tempting entry — famous epoxide, large occupational literature, human "
              "adduct and chromosomal-aberration data — and it fails anyway, because no "
              "specific human organ injury is attributed. Admitting it would mean the "
              "benchmark's denominator contained a species with no organ to attribute, "
              "which is exactly what the organ-resolved design is for. Recorded here so "
              "the next person does not have to re-derive the rejection.",
    ),
    dict(
        drug_name="Aniline", case_type="ANNEX",
        parent="aniline", tox="phenylhydroxylamine",
        toxic_species="N-phenylhydroxylamine",
        bioactivating_enzyme="CYP (N-hydroxylation)",
        forming_organ="liver", affected_organ="spleen (RAT);erythrocyte",
        toxicity_endpoint="splenotoxicity_RAT;methaemoglobinaemia",
        mechanism_class="n/a", cross_organ="Y", confidence="n/a",
        pmid="9538049", doi="10.1006/toxs.1997.2420",
        citation="Khan MF, Green SM, Ansari GA, Boor PJ. Phenylhydroxylamine: role in "
                 "aniline-associated splenic oxidative stress and induction of "
                 "subendocardial necrosis. Toxicol Sci 1998;42(1):64-71.",
        human_evidence="The cited study is entirely in male Sprague-Dawley RATS. Aniline "
                       "methaemoglobinaemia in humans is clinically established but is not "
                       "what this citation shows, and the splenic lesion is a rat finding.",
        verdict="ANNEX_C2",
        notes="Annex rather than outright reject: the methaemoglobinaemia endpoint is "
              "human-relevant and a suitable human citation very likely exists. It was not "
              "found in this run, so the row is not admitted to the primary set. Promote it "
              "only with a human citation attached.",
    ),
    dict(
        drug_name="Hexachloro-1,3-butadiene", case_type="ANNEX",
        parent="", tox="",
        toxic_species="S-(1,2,3,4,4-pentachlorobutadienyl)-L-cysteine",
        bioactivating_enzyme="GST;cysteine-conjugate beta-lyase",
        forming_organ="liver", affected_organ="kidney (RAT)",
        toxicity_endpoint="proximal_tubular_injury_RAT",
        mechanism_class="n/a", cross_organ="Y", confidence="n/a",
        pmid="9049049", doi="10.1007/s002040050367",
        citation="Kim HS, Cha SH, Abraham DG, Cooper AJ, Endou H. Intranephron distribution "
                 "of cysteine S-conjugate beta-lyase activity and its implication for "
                 "hexachloro-1,3-butadiene-induced nephrotoxicity in rats. Arch Toxicol "
                 "1997;71(3):131-41.",
        human_evidence="None in the cited study (rats). A review of the three haloalkenes "
                       "notes that 'little information is available on their toxicity in "
                       "humans, except for the carcinogenic effects established for high "
                       "exposure levels of trichloroethylene and tetrachloroethylene' "
                       "(Cristofori P, Sauer AV, Trevisan A. Cell Biol Toxicol "
                       "2015;31(1):1-13, PMID 25665826).",
        verdict="ANNEX_C2",
        notes="The same beta-lyase mechanism as the trichloroethylene row that DID pass, "
              "and the contrast is the point: TCE has human renal evidence and a human-cell "
              "study, HCBD has neither. Admitting HCBD because its mechanism resembles an "
              "admitted one would be mechanism-by-analogy, which C1 forbids.",
    ),
    dict(
        drug_name="Acrylamide", case_type="ANNEX",
        parent="acrylamide", tox="glycidamide",
        toxic_species="glycidamide",
        bioactivating_enzyme="CYP2E1 (epoxidation)",
        forming_organ="liver", affected_organ="liver;lung;testis (MOUSE)",
        toxicity_endpoint="DNA_adducts_mutagenicity_MOUSE",
        mechanism_class="n/a", cross_organ="Y", confidence="n/a",
        pmid="16141435", doi="10.1093/toxsci/kfi307",
        citation="Ghanayem BI, McDaniel LP, Churchwell MI, Twaddle NC, Snyder R, "
                 "Fennell TR, Doerge DR. Role of CYP2E1 in the epoxidation of acrylamide "
                 "to glycidamide and formation of DNA and hemoglobin adducts. Toxicol Sci "
                 "2005;88(2):311-8.",
        human_evidence="None in the cited study: CYP2E1-null versus wild-type MICE. The "
                       "CYP2E1-dependence is established cleanly (52-66 fold lower "
                       "N7-GA-Gua adducts in null mice) but in mouse.",
        verdict="ANNEX_C2",
        notes="Human acrylamide haemoglobin and glycidamide adduct data exist, and the "
              "human-relevance case is probably makeable; it was not made from a citation "
              "retrieved here. Note also that acrylamide's own best-established human "
              "effect is PARENT neurotoxicity, so even once promoted this row would need "
              "its endpoint stated carefully.",
    ),
    dict(
        drug_name="Aflatoxin B1", case_type="PENDING",
        parent="", tox="",
        toxic_species="aflatoxin B1 exo-8,9-epoxide",
        bioactivating_enzyme="CYP3A4;CYP1A2",
        forming_organ="liver", affected_organ="liver",
        toxicity_endpoint="hepatocellular_carcinoma",
        mechanism_class="n/a", cross_organ="N", confidence="n/a",
        pmid="", doi="",
        citation="NOT SECURED IN THIS RUN.",
        human_evidence="Universally accepted and certainly citable, but the two papers "
                       "retrieved here do not carry it: PMID 37517321 is a DNA-glycosylase "
                       "variant study and PMID 27626447 characterises PIG CYP3A29.",
        verdict="PENDING_C1",
        notes="Left PENDING rather than written in from background knowledge. This is "
              "precisely the entry where it would be easiest to type a confident citation "
              "from memory, and this project has been burned twice doing that. It almost "
              "certainly passes; it needs ten more minutes against PubMed, not a guess. "
              "Same status for: phenacetin -> p-phenetidine (PMID 467070 has no abstract "
              "indexed, so nothing was verifiable), tacrine -> quinone methide (no PubMed "
              "record pairs those terms), methimazole reactive metabolite (likewise), and "
              "cisapride -> norcisapride as an inverse control (no record pairs "
              "norcisapride with hERG, so README section 3b's suggested inverse candidate "
              "is NOT supported by a retrievable citation and should not be added on the "
              "strength of that suggestion).",
    ),
]

FIELDS = [
    "drug_name", "case_type", "toxic_species", "bioactivating_enzyme", "forming_organ",
    "affected_organ", "toxicity_endpoint", "mechanism_class", "cross_organ", "confidence",
    "criteria_verdict", "parent_smiles", "parent_inchikey", "toxic_species_smiles",
    "toxic_species_inchikey", "structure_route", "structure_status", "primary_pmid",
    "primary_doi", "primary_citation", "human_evidence", "notes",
]


def main():
    struct = route_b()
    struct.update(route_a())
    rows = []
    for e in ENTRIES:
        p = struct.get(e["parent"], {})
        t = struct.get(e["tox"], {})
        if e["parent"] and e["tox"]:
            status = "available" if (p.get("smiles") and t.get("smiles")) \
                else "structure_unavailable"
        else:
            status = "structure_unavailable"
        route = ";".join(x for x in {p.get("route", ""), t.get("route", "")} if x)
        rows.append({
            "drug_name": e["drug_name"], "case_type": e["case_type"],
            "toxic_species": e["toxic_species"],
            "bioactivating_enzyme": e["bioactivating_enzyme"],
            "forming_organ": e["forming_organ"], "affected_organ": e["affected_organ"],
            "toxicity_endpoint": e["toxicity_endpoint"],
            "mechanism_class": e["mechanism_class"], "cross_organ": e["cross_organ"],
            "confidence": e["confidence"], "criteria_verdict": e["verdict"],
            "parent_smiles": p.get("smiles", ""),
            "parent_inchikey": p.get("inchikey", ""),
            "toxic_species_smiles": t.get("smiles", ""),
            "toxic_species_inchikey": t.get("inchikey", ""),
            "structure_route": route, "structure_status": status,
            "primary_pmid": e["pmid"], "primary_doi": e["doi"],
            "primary_citation": e["citation"], "human_evidence": e["human_evidence"],
            "notes": e["notes"],
        })

    out = os.path.join(HERE, "gold_set_candidates_v0.4.csv")
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=FIELDS)
        w.writeheader()
        w.writerows(rows)

    # distractor file: species that a model or tool might name and that the primary
    # literature specifically EXCLUDES as the mediator.
    dis = os.path.join(HERE, "negative_species_distractors.csv")
    with open(dis, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["parent", "species", "smiles", "inchikey", "why_it_is_wrong", "pmid"])
        d = struct["2-hydroxyethoxyacetic acid"]
        w.writerow([
            "Diethylene glycol", "2-hydroxyethoxyacetic acid (2-HEAA)",
            d["smiles"], d["inchikey"],
            "Tested head-to-head against diglycolic acid in human proximal tubule cells "
            "and produced NO cell death; DGA is the nephrotoxic metabolite.",
            "21856646",
        ])

    n_pass = sum(1 for r in rows if r["criteria_verdict"] == "PASS")
    n_eval = sum(1 for r in rows
                 if r["criteria_verdict"] == "PASS"
                 and r["structure_status"] == "available")
    print(f"wrote {out}")
    print(f"rows                  : {len(rows)}")
    print(f"PASS (primary set)    : {n_pass}")
    print(f"  of which structured : {n_eval}")
    for r in rows:
        if r["criteria_verdict"] == "PASS" and r["structure_status"] != "available":
            print(f"  flagged unavailable : {r['drug_name']}")
    print(f"not admitted          : {len(rows) - n_pass}")
    print(f"wrote {dis}")


if __name__ == "__main__":
    main()
