# drugbank-id-bridge

A drug catalogue keyed by **DrugBank IDs**, rebuilt entirely from open, redistributable
sources. No data was downloaded from DrugBank.

The `DBxxxxx` identifiers come from the ChEMBL ↔ DrugBank mapping that
[UniChem](https://www.ebi.ac.uk/unichem/) (EMBL-EBI) publishes under CC0. Structures come
from ChEMBL; names, approval status and targets from ChEMBL and DrugCentral.

Built for compound–protein interaction (CPI) screening, where the pipeline needs an
identifier and a structure — not curated prose.

## Why this exists

Our screening pipeline took DrugBank as its compound input. As of October 2026 the academic
downloads returned "Temporarily unavailable" from our environment, which broke
reproducibility: nobody could regenerate the input, including us a few months later.

Keeping an older local copy was not an option either. DrugBank's licence restricts
redistribution, so a pipeline whose input cannot be published is reproducible only by
people who already hold the data.

The observation that solved it: the pipeline consumes exactly two fields — the `DBxxxxx` ID
and the structure — and the ID mapping is openly published. This repository is that
reconstruction.

**This is not a DrugBank mirror and does not circumvent their licence or access controls.**
UniChem publishes cross-references precisely so identifiers from different databases can be
joined. DrugBank's own data is not used, copied or redistributed here.

## What's in it

| | |
| --- | --- |
| Compounds (distinct DrugBank IDs) | 11,168 |
| With a name | 8,847 |
| With at least one curated human target | 2,262 |
| At ChEMBL `max_phase = 4` (approved somewhere) | 1,880 |
| Flagged withdrawn | 237 |
| Within the screening filter (≥ 15 heavy atoms, MW 200–900) | 9,256 |
| Drug–target pairs | 21,222 |

### Files

| File | Contents |
| --- | --- |
| `data/farmacos.csv` | Main table, one row per DrugBank ID, 29 columns. |
| `data/compounds_all.txt` | `DBxxxxx<TAB>SMILES`, all 11,168 compounds. |
| `data/compounds_druglike.txt` | 9,256 compounds, fragments and solvents removed. |
| `data/compounds_approved.txt` | 3,697 compounds with evidence of clinical use. |
| `data/alvos_drugcentral.tsv` | Drug–target pairs, long format, with gene, UniProt and MOA. |
| `data/estatisticas.json` | Counts for this build. |
| `build_banco.py` | The script that generates everything above. |

### A note on column names

Column headers and categorical values are in Portuguese, since the project they came from
is. The gloss:

| Column | Meaning |
| --- | --- |
| `nome`, `sinonimos` | name, synonyms |
| `formula`, `mw`, `heavy_atoms`, `logp`, `hbd`, `hba`, `tpsa`, `rot_bonds` | RDKit descriptors |
| `status_aprovacao` | approval status (see below) |
| `max_phase_chembl`, `ano_primeira_aprovacao`, `retirado` | ChEMBL max phase, first approval year, withdrawn flag |
| `tipo_molecula`, `via_oral`, `produto_natural`, `classe_indicacao` | molecule type, oral, natural product, indication class |
| `em_drugcentral`, `drugcentral_id`, `inn_drugcentral`, `cas_rn` | DrugCentral presence, ID, INN, CAS registry number |
| `alvos_genes`, `n_alvos` | target genes (pipe-separated), target count |

`status_aprovacao` values: `aprovado` (approved), `fase 1`–`fase 3` (phase 1–3),
`pre-clinico/early`, `comercializado (DrugCentral)` (marketed per DrugCentral, no phase
reported), `retirado do mercado` (withdrawn), `nao informado` (not reported),
`desconhecido` (unknown).

## Usage

The compound lists are tab-separated `ID<TAB>SMILES`, which most screening scripts take
directly:

```bash
python screen.py --compounds data/compounds_druglike.txt \
                 --proteins  your_proteins.txt \
                 --out       runs/first_pass
```

**Use `compounds_druglike.txt`, not `compounds_all.txt`, for anything you intend to read as
a ranking.** See the warning below.

## Read this before interpreting a ranking

In an earlier run, the top of our ranking was ethanol, isopropanol, glycerol, Tris and
citric acid.

None of these is a drug candidate. They are crystallisation additives: they appear in
deposited structures because they were in the buffer, and the model learned that molecules
sitting near proteins are ligands. Combined with a general bias toward small molecules,
this produces a ranking that looks like a result and is an artefact.

Hence `compounds_druglike.txt`: ≥ 15 heavy atoms, MW 200–900. The filter is deliberately
crude. It does not select good candidates; it removes things that could never be one.

**But do not drop the unnamed entries.** FAD (`DB03147`) ranked second against a
thioredoxin reductase in the same run — a flavoenzyme, which genuinely binds FAD. The 2,321
unnamed compounds are mostly crystallographic ligands and cofactors with no preferred name
in ChEMBL. They are noise in a candidate list and free positive controls during validation.
Keep both lists for that reason.

## Sources, versions and licences

| Source | File / endpoint | Version | Licence |
| --- | --- | --- | --- |
| UniChem (EMBL-EBI) | `wholeSourceMapping/src_id1/src1src2.txt.gz` | retrieved 2026-11-27 | CC0 1.0 |
| ChEMBL (EMBL-EBI) | `chembl_37_chemreps.txt.gz` | ChEMBL 37 | CC BY-SA 3.0 |
| ChEMBL (EMBL-EBI) | REST API `/chembl/api/data/molecule` | ChEMBL 37 | CC BY-SA 3.0 |
| DrugCentral (UNM) | `structures.smiles.tsv` | 2021-09-01 | CC BY-SA 4.0 |
| DrugCentral (UNM) | `drug.target.interaction.tsv.gz` | 2027 | CC BY-SA 4.0 |

## Licence

Two licences, and the distinction matters:

- **Code** (`build_banco.py`) — MIT, see [`LICENSE`](LICENSE).
- **Data** (everything under `data/`) — CC BY-SA 4.0, see [`DATA_LICENSE`](DATA_LICENSE).
  Inherited from ChEMBL and DrugCentral. ShareAlike is viral: a redistributed copy of the
  tables carries the same licence, and attribution is required.

Results computed from the data — scores, rankings, figures — are your own work, not an
adaptation of the dataset. [`DATA_LICENSE`](DATA_LICENSE) spells out where that line falls.

## How to cite

`CITATION.cff` in the repository root carries this in machine-readable form, including the
upstream references, so GitHub's "Cite this repository" button and most reference managers
pick it up directly.

Cite the upstream sources, not just this repository:

- **ChEMBL 37** — Zdrazil B. et al. The ChEMBL Database in 2023. *Nucleic Acids Research* (2024).
- **DrugCentral** — Avram S. et al. DrugCentral 2023 extends human clinical data and
  integrates veterinary drugs. *Nucleic Acids Research* (2023).
- **UniChem** — Chambers J. et al. UniChem: a unified chemical structure cross-referencing
  and identifier tracking system. *Journal of Cheminformatics* (2013).

## Reproducing

```bash
mkdir dl && cd dl
curl -O https://ftp.ebi.ac.uk/pub/databases/chembl/UniChem/data/wholeSourceMapping/src_id1/src1src2.txt.gz
curl -O https://ftp.ebi.ac.uk/pub/databases/chembl/ChEMBLdb/latest/chembl_37_chemreps.txt.gz
curl -O https://unmtid-dbs.net/download/DrugCentral/2021_09_01/structures.smiles.tsv
curl -O https://unmtid-dbs.net/download/DrugCentral/2027/drug.target.interaction.tsv.gz
cd ..

pip install rdkit
python3 build_banco.py dl data
```

Roughly 15 minutes, most of it waiting on the ChEMBL API. Responses are cached in
`cache_chembl_api.json`, so a re-run is fast.

The pipeline: load the UniChem mapping → keep ChEMBL entries that have a DrugBank
cross-reference → pull SMILES and InChI from ChEMBL → standardise with RDKit (`Cleanup`,
`LargestFragmentChooser`, `Uncharger`) and compute descriptors → enrich with the ChEMBL API
→ join DrugCentral by InChIKey → emit the tables.

No SMILES failed RDKit sanitisation in this build: zero invalid, zero empty.

## What this is not

Worth more attention than the counts above.

1. **It is not DrugBank.** The curated text is absent — pharmacokinetics, drug–drug
   interactions, indications in prose, toxicity, metabolic pathways. None of that is open,
   and none of it was reconstructed.
2. **Coverage is "has a structure in ChEMBL", not "small molecule".** 10,859 rows are
   `Small molecule`, but 142 are proteins and 21 oligosaccharides — goserelin and gramicidin
   D, both peptides, are among the first rows. Antibodies and vaccines are absent because
   they have no structure in ChEMBL, not because they were filtered out.
3. **SMILES are ChEMBL's registered form**, which can differ from DrugBank's: salt vs free
   base, stereochemistry, tautomer. Every structure was desalted and neutralised, so the
   `smiles` column holds the neutral parent.
4. **Approval status is an approximation.** `max_phase = 4` means "approved somewhere",
   without a reliable agency or date. For per-agency approval dates, use the full
   DrugCentral SQL dump.
5. **Targets come from DrugCentral** and cover 2,262 compounds. The classification does not
   map onto DrugBank's.
6. **There is no ranking.** This is the whole catalogue. Ordering is the model's job.

## Evaluated and not used

- **Broad Drug Repurposing Hub** — would add clinical phase and mechanism of action for
  ~6,800 compounds and remains the most useful addition. Not retrieved: the server's TLS
  certificate chain did not validate in our environment. Cross-joining by InChIKey is
  straightforward for anyone who can download it.
- **ZINC / CartBlanche** — the right choice for *docking*, not for this catalogue. Its value
  is 3D conformers protonated at physiological pH; it carries no trade name, approval status
  or target. The natural pairing is to screen here, then look up ZINC IDs for the top hits.
- **Full DrugCentral SQL dump** — carries per-agency approval dates (FDA/EMA/PMDA). Hundreds
  of megabytes and a PostgreSQL instance; `structures.smiles.tsv` plus ChEMBL `max_phase`
  covered what screening needed.
