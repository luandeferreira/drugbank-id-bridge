#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Monta um banco de farmacos equivalente ao DrugBank a partir de fontes abertas
e redistribuiveis, preservando os IDs DBxxxxx pelo mapeamento do UniChem.

Fontes (baixadas separadamente, ver README):
  dl/src1src2.txt.gz            UniChem whole-source mapping ChEMBL(1) <-> DrugBank(2)
  dl/chembl_37_chemreps.txt.gz  ChEMBL 37, SMILES/InChI/InChIKey canonicos
  dl/structures.smiles.tsv      DrugCentral (2021_09_01), SMILES + INN + CAS
  dl/drug.target.interaction.tsv.gz  DrugCentral (2027), alvos e MOA
  API ChEMBL                    nome preferido, max_phase, ano de aprovacao, sinonimos

Uso: python3 build_banco.py <dir_downloads> <dir_saida>
"""
import csv, gzip, json, os, sys, time, urllib.request

from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors, rdMolDescriptors
from rdkit.Chem.MolStandardize import rdMolStandardize

RDLogger.DisableLog("rdApp.*")

DL = sys.argv[1]
OUT = sys.argv[2]
os.makedirs(OUT, exist_ok=True)
p = lambda *a: os.path.join(DL, *a)

# ---------------------------------------------------------------- 1. UniChem
chembl2db = {}
with gzip.open(p("src1src2.txt.gz"), "rt") as f:
    next(f)
    for line in f:
        c, d = line.rstrip("\n").split("\t")[:2]
        chembl2db.setdefault(c, set()).add(d)
print("UniChem: %d ChEMBL ids -> %d DrugBank ids"
      % (len(chembl2db), len({d for s in chembl2db.values() for d in s})))

# ------------------------------------------------- 2. ChEMBL chemreps (SMILES)
recs = {}
with gzip.open(p("chembl_37_chemreps.txt.gz"), "rt") as f:
    header = next(f)
    for line in f:
        parts = line.rstrip("\n").split("\t")
        if len(parts) < 4:
            continue
        cid, smiles, inchi, key = parts[0], parts[1], parts[2], parts[3]
        if cid in chembl2db:
            recs[cid] = {"smiles": smiles, "inchi": inchi, "inchikey": key}
print("ChEMBL: %d dos %d ids do mapeamento tem estrutura" % (len(recs), len(chembl2db)))

# -------------------------------------- 3. limpeza com RDKit (dessalgar etc.)
chooser = rdMolStandardize.LargestFragmentChooser()
uncharger = rdMolStandardize.Uncharger()
clean = {}
descartados = {"smiles_invalido": 0, "sem_atomo": 0}
for cid, r in recs.items():
    mol = Chem.MolFromSmiles(r["smiles"])
    if mol is None:
        descartados["smiles_invalido"] += 1
        continue
    try:
        mol = rdMolStandardize.Cleanup(mol)
        mol = chooser.choose(mol)
        mol = uncharger.uncharge(mol)
    except Exception:
        descartados["smiles_invalido"] += 1
        continue
    if mol is None or mol.GetNumHeavyAtoms() == 0:
        descartados["sem_atomo"] += 1
        continue
    smi = Chem.MolToSmiles(mol)
    clean[cid] = {
        "smiles": smi,
        "inchi": r["inchi"],
        "inchikey": r["inchikey"],
        "inchikey_dessalgado": Chem.MolToInchiKey(mol) or "",
        "formula": rdMolDescriptors.CalcMolFormula(mol),
        "mw": round(Descriptors.MolWt(mol), 2),
        "heavy_atoms": mol.GetNumHeavyAtoms(),
        "logp": round(Descriptors.MolLogP(mol), 2),
        "hbd": rdMolDescriptors.CalcNumHBD(mol),
        "hba": rdMolDescriptors.CalcNumHBA(mol),
        "tpsa": round(rdMolDescriptors.CalcTPSA(mol), 1),
        "rot_bonds": rdMolDescriptors.CalcNumRotatableBonds(mol),
    }
print("RDKit: %d limpos, descartados %s" % (len(clean), descartados))

# ------------------------------------------------------ 4. DrugCentral (nomes)
dc_by_key = {}
with open(p("structures.smiles.tsv"), newline="", encoding="utf-8", errors="replace") as f:
    for row in csv.DictReader(f, delimiter="\t"):
        k = (row.get("InChIKey") or "").strip()
        if k:
            dc_by_key[k] = {"id": row.get("ID", ""), "inn": (row.get("INN") or "").strip(),
                            "cas": (row.get("CAS_RN") or "").strip()}
        k14 = k.split("-")[0]
        if k14:
            dc_by_key.setdefault("14:" + k14, dc_by_key[k] if k else {})
print("DrugCentral: %d estruturas" % sum(1 for k in dc_by_key if not k.startswith("14:")))

# ------------------------------------------- 5. DrugCentral (alvos humanos/MOA)
alvos = {}
with gzip.open(p("drug.target.interaction.tsv.gz"), "rt", encoding="utf-8", errors="replace") as f:
    for row in csv.DictReader(f, delimiter="\t", quotechar='"'):
        sid = (row.get("STRUCT_ID") or "").strip()
        gene = (row.get("GENE") or "").strip()
        if not sid or not gene:
            continue
        alvos.setdefault(sid, []).append({
            "gene": gene,
            "alvo": (row.get("TARGET_NAME") or "").strip(),
            "classe": (row.get("TARGET_CLASS") or "").strip(),
            "acao": (row.get("ACTION_TYPE") or "").strip(),
            "moa": (row.get("MOA") or "").strip(),
            "organismo": (row.get("ORGANISM") or "").strip(),
            "uniprot": (row.get("ACCESSION") or "").strip(),
        })
print("DrugCentral: alvos para %d estruturas" % len(alvos))

# ------------------------------------- 6. API ChEMBL (nome, fase, sinonimos)
CAMPOS = ("molecule_chembl_id,pref_name,max_phase,first_approval,withdrawn_flag,"
          "molecule_type,oral,natural_product,molecule_synonyms,indication_class")
CACHE = os.path.join(OUT, "cache_chembl_api.json")
meta = {}
if os.path.exists(CACHE):
    meta = json.load(open(CACHE, encoding="utf-8"))
    print("cache da API ChEMBL: %d compostos" % len(meta))
ids = [i for i in sorted(clean) if i not in meta]
LOTE = 40
for i in range(0, len(ids), LOTE):
    lote = ids[i:i + LOTE]
    url = ("https://www.ebi.ac.uk/chembl/api/data/molecule.json?limit=%d"
           "&molecule_chembl_id__in=%s&only=%s" % (LOTE, ",".join(lote), CAMPOS))
    for tent in range(4):
        try:
            with urllib.request.urlopen(url, timeout=90) as r:
                data = json.loads(r.read().decode())
            break
        except Exception as e:
            if tent == 3:
                print("  falhou lote %d: %s" % (i, e)); data = {"molecules": []}
            else:
                time.sleep(2 * (tent + 1))
    for m in data.get("molecules", []):
        sin = []
        for s in (m.get("molecule_synonyms") or []):
            v = (s.get("molecule_synonym") or "").strip()
            if v and v.lower() not in [x.lower() for x in sin]:
                sin.append(v)
        meta[m["molecule_chembl_id"]] = {
            "nome": (m.get("pref_name") or "").strip(),
            "sinonimos": "; ".join(sin[:15]),
            "max_phase": m.get("max_phase") or "",
            "first_approval": m.get("first_approval") or "",
            "withdrawn": m.get("withdrawn_flag"),
            "tipo": m.get("molecule_type") or "",
            "oral": m.get("oral"),
            "natural": m.get("natural_product"),
            "classe_indicacao": (m.get("indication_class") or "").strip(),
        }
    if (i // LOTE) % 25 == 0:
        print("  API ChEMBL %d/%d" % (i, len(ids)), flush=True)
json.dump(meta, open(CACHE, "w", encoding="utf-8"), ensure_ascii=False)
print("API ChEMBL: metadados de %d compostos" % len(meta))

# --------------------------------------------------------------- 7. tabela
COLS = ["drugbank_id", "chembl_id", "nome", "sinonimos", "smiles", "inchi", "inchikey",
        "formula", "mw", "heavy_atoms", "logp", "hbd", "hba", "tpsa", "rot_bonds",
        "status_aprovacao", "max_phase_chembl", "ano_primeira_aprovacao", "retirado",
        "tipo_molecula", "via_oral", "produto_natural", "classe_indicacao", "em_drugcentral",
        "drugcentral_id", "inn_drugcentral", "cas_rn", "alvos_genes", "n_alvos"]

FASE = {"4.0": "aprovado", "4": "aprovado", "3.0": "fase 3", "3": "fase 3",
        "2.0": "fase 2", "2": "fase 2", "1.0": "fase 1", "1": "fase 1",
        "0.5": "pre-clinico/early", "-1.0": "desconhecido", "-1": "desconhecido",
        "0.0": "nao informado", "0": "nao informado", "": "nao informado"}

linhas = []
for cid, c in clean.items():
    m = meta.get(cid, {})
    dc = dc_by_key.get(c["inchikey"]) or dc_by_key.get("14:" + c["inchikey"].split("-")[0]) or {}
    dcid = dc.get("id", "")
    av = alvos.get(dcid, []) if dcid else []
    genes = sorted({a["gene"] for a in av if a["gene"]})
    fase = str(m.get("max_phase") or "")
    status = FASE.get(fase, fase)
    if m.get("withdrawn"):
        status = "retirado do mercado"
    elif dcid and status in ("nao informado", "desconhecido", "pre-clinico/early"):
        status = "comercializado (DrugCentral)"
    for db in sorted(chembl2db[cid]):
        linhas.append({
            "drugbank_id": db, "chembl_id": cid, "nome": m.get("nome") or dc.get("inn", ""),
            "sinonimos": m.get("sinonimos", ""), "smiles": c["smiles"], "inchi": c["inchi"],
            "inchikey": c["inchikey"], "formula": c["formula"], "mw": c["mw"],
            "heavy_atoms": c["heavy_atoms"], "logp": c["logp"], "hbd": c["hbd"],
            "hba": c["hba"], "tpsa": c["tpsa"], "rot_bonds": c["rot_bonds"],
            "status_aprovacao": status, "max_phase_chembl": fase,
            "ano_primeira_aprovacao": m.get("first_approval", ""),
            "retirado": "sim" if m.get("withdrawn") else "nao",
            "tipo_molecula": m.get("tipo", ""),
            "via_oral": "sim" if m.get("oral") else ("nao" if m.get("oral") is False else ""),
            "produto_natural": "sim" if m.get("natural") else ("nao" if m.get("natural") is False else ""),
            "classe_indicacao": m.get("classe_indicacao", ""),
            "em_drugcentral": "sim" if dcid else "nao",
            "drugcentral_id": dcid, "inn_drugcentral": dc.get("inn", ""),
            "cas_rn": dc.get("cas", ""), "alvos_genes": "|".join(genes), "n_alvos": len(genes),
        })
linhas.sort(key=lambda r: r["drugbank_id"])

with open(os.path.join(OUT, "farmacos.csv"), "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, fieldnames=COLS)
    w.writeheader()
    w.writerows(linhas)

# listas no formato do screen.py: "<id>\t<SMILES>"
def escreve(nome, sel):
    vistos = set()
    with open(os.path.join(OUT, nome), "w", encoding="utf-8") as f:
        n = 0
        for r in sel:
            if r["drugbank_id"] in vistos:
                continue
            vistos.add(r["drugbank_id"])
            f.write("%s\t%s\n" % (r["drugbank_id"], r["smiles"]))
            n += 1
    print("%s: %d compostos" % (nome, n))
    return n

n_all = escreve("compounds_all.txt", linhas)
aprov = [r for r in linhas if r["em_drugcentral"] == "sim"
         or r["status_aprovacao"] in ("aprovado", "comercializado (DrugCentral)",
                                      "retirado do mercado")]
n_apr = escreve("compounds_approved.txt", aprov)
drug = [r for r in linhas if r["heavy_atoms"] >= 15 and 200 <= r["mw"] <= 900]
n_dru = escreve("compounds_druglike.txt", drug)

# alvos, formato longo
with open(os.path.join(OUT, "alvos_drugcentral.tsv"), "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f, delimiter="\t")
    w.writerow(["drugbank_id", "nome", "gene", "alvo", "classe_alvo", "tipo_acao",
                "mecanismo_de_acao", "uniprot", "organismo"])
    n = 0
    for r in linhas:
        for a in alvos.get(r["drugcentral_id"], []) if r["drugcentral_id"] else []:
            w.writerow([r["drugbank_id"], r["nome"], a["gene"], a["alvo"], a["classe"],
                        a["acao"], "sim" if a["moa"] in ("1", "1.0") else "", a["uniprot"],
                        a["organismo"]])
            n += 1
print("alvos_drugcentral.tsv: %d pares farmaco-alvo" % n)

est = {
    "compostos_unicos_drugbank_id": len({r["drugbank_id"] for r in linhas}),
    "linhas": len(linhas),
    "com_nome": sum(1 for r in linhas if r["nome"]),
    "com_alvo": sum(1 for r in linhas if r["n_alvos"]),
    "aprovados_ou_comercializados": n_apr,
    "em_drugcentral": sum(1 for r in linhas if r["em_drugcentral"] == "sim"),
    "druglike_HA15_MW200_900": n_dru,
    "pares_unichem": sum(len(v) for v in chembl2db.values()),
    "chembl_sem_estrutura": len(chembl2db) - len(recs),
    "descartados_rdkit": descartados,
}
with open(os.path.join(OUT, "estatisticas.json"), "w", encoding="utf-8") as f:
    json.dump(est, f, indent=2, ensure_ascii=False)
print(json.dumps(est, indent=2, ensure_ascii=False))
