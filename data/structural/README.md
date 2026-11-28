# Data for the structural bioinformatics practical (week 10)

Everything the week 10 exercises need, so that no exercise depends on a web service staying
up or on a queue finishing in time.

## Sequences

| file | protein | UniProt | length |
|---|---|---|---|
| `hba_human.fasta` | haemoglobin subunit alpha | P69905 | 142 aa |
| `hbb_human.fasta` | haemoglobin subunit beta | P68871 | 147 aa |
| `leghemoglobin_soybean.fasta` | leghemoglobin 4, soybean | P02236 | 145 aa |
| `nipah_g_glycoprotein.fasta` | Nipah virus attachment glycoprotein G | - | 602 aa |

Downloaded from UniProt (`https://rest.uniprot.org/uniprotkb/<accession>.fasta`).

## Predicted structures

| file | what it is |
|---|---|
| `hbb_esmfold_reference.pdb` | ESMFold model of human haemoglobin beta, made with the ESM Atlas API on 2026-11-28 (exercise 10.3 fallback) |
| `nipah_g_model.cif`, `nipah_g_model.pdb` | AlphaFold 3 model of the Nipah G glycoprotein (exercise 10.4) |
| `nipah_g_glycosylated_model.cif` | the same protein modelled with N-glycans attached (exercise 10.4) |
| `adrb2_model.cif` | AlphaFold 3 model of the beta-2 adrenergic receptor (exercise 10.5) |
| `adrb2_membrane_model.cif` | the receptor modelled together with fatty acids as a membrane mimic |
| `adrb2_arrb2_model.cif` | the receptor with beta-arrestin-2 |
| `adrb2_phospho_arrb2_model.cif` | the same complex with phosphorylated serines in the receptor tail |

The AlphaFold 3 models were computed on the AlphaFold Server (https://alphafoldserver.com/)
for this course. Keep the first line of each `.cif` file: it is the link to the AlphaFold
Server output terms, under which these files may be shared for non-commercial use.

The ESMFold model carries pLDDT in the B-factor column on a **0-1** scale, while AlphaFold
files use **0-100**. See exercise 10.3.
