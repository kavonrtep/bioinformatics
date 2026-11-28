# Protein structure databases - UniProt, PDB, AlphaFold DB

Introduction slides: [structure_intro.pdf](./slides/structure_intro.pdf)

One protein runs through the whole practical: **human haemoglobin**. It is an old friend of
structural biology (the first protein structures ever solved were haemoglobin and myoglobin),
it is small, and it is the textbook example of a disease caused by a single amino acid change.

Three databases answer three different questions:

| database | question it answers | address |
|---|---|---|
| **UniProt** | what is this protein, what does it do, what is its sequence | https://www.uniprot.org/ |
| **PDB** (RCSB / PDBe) | which 3D structures were **measured** experimentally | https://www.rcsb.org/ , https://www.ebi.ac.uk/pdbe/ |
| **AlphaFold DB** | what does the **predicted** structure look like, and how much of it can be trusted | https://alphafold.ebi.ac.uk |

The two proteins used below:

- **P69905** - haemoglobin subunit alpha, 142 aa
- **P68871** - haemoglobin subunit beta, 147 aa (the sickle cell mutation sits in this chain)

---

### Exercise 10.1 - From a sequence to a structure

#### a) UniProt: the protein entry

1. Go to [UniProt](https://www.uniprot.org/) and search for `P68871`. Open the entry
   [HBB_HUMAN](https://www.uniprot.org/uniprotkb/P68871/entry).
2. Read the header: what is the length of the sequence? Which gene codes for it?
3. Open the **Disease & Variants** section. Find the entry for **sickle cell disease**.
   Which amino acid is exchanged for which, and at which position?
4. Open the **Structure** section. It lists:
   - experimental structures from the PDB (there are hundreds for haemoglobin),
   - a predicted structure from AlphaFold DB.
   Note the **Positions** column: many PDB chains do not cover the whole sequence.

> **Numbering trap.** UniProt counts the sequence as it is translated, starting with the
> initiator methionine. Crystallographers number the **mature** protein, after the Met is cut
> off. So the sickle cell position is residue **7** in UniProt and residue **6** in the PDB
> files. Whenever you compare a database position with a structure, check which of the two
> numbering systems you are in.

#### b) PDB: experimental structures

5. Go to [RCSB PDB](https://www.rcsb.org/) and open entry **4HHB**
   ([link](https://www.rcsb.org/structure/4HHB)) - human deoxyhaemoglobin, solved by Max Perutz's
   group and deposited in 1984.
6. From the Structure Summary page, record:
   - the experimental **Method** and the **Resolution**,
   - how many chains the structure has and what they are (look at *Macromolecules*),
   - which ligands are present (look at *Small Molecules*).
7. Now open **1A01** ([link](https://www.rcsb.org/structure/1A01)), a mutant haemoglobin from 1998
   at a similar resolution, and compare the **wwPDB Validation** slider box on both pages:
   - Clashscore
   - Ramachandran outliers
   - Sidechain outliers
   - R-work / R-free (in the *Experimental Data Snapshot*)

   Which of the two structures is better? Is the better structure the one with the better
   resolution?

8. Search the PDB for `P68871` and compare what you get when you search in **all fields**
   against **Accession codes only** (the suggestion drop-down offers both). Sort the results by
   resolution. How many structures are there?

#### c) AlphaFold DB: the predicted structure

9. Open the AlphaFold entry for haemoglobin beta:
   [https://alphafold.ebi.ac.uk/entry/P68871](https://alphafold.ebi.ac.uk/entry/P68871).
10. The model is coloured by **pLDDT**, the model's own confidence in each residue
    (0-100: dark blue = very high, light blue = confident, yellow = low, orange = very low).
    Which parts of haemoglobin beta are less confident, and why might that be?
11. Open the **PAE** (Predicted Aligned Error) plot. pLDDT says "is this residue placed well
    locally"; PAE says "if I look at the structure from residue *i*, do I know where residue *j*
    is". Drag a box over part of the plot to highlight the corresponding part of the 3D model.
12. Compare with a harder protein: the beta-2 adrenergic receptor
    [P07550](https://alphafold.ebi.ac.uk/entry/P07550), a membrane receptor of 413 aa.
    Where is the model confident, and where does it essentially say *"I don't know"*?

#### d) AlphaMissense: does the model know the disease?

The AlphaFold entry page also carries **AlphaMissense** predictions: for every position, the
predicted effect of changing that amino acid into each of the other 19.

13. Back on the [P68871 entry](https://alphafold.ebi.ac.uk/entry/P68871), open the
    **Annotations** tab and switch on the AlphaMissense heatmap.
14. Find position **7** (remember the numbering trap: this is the sickle cell position, beta-6
    in the structure papers) and read off what AlphaMissense predicts for **Glu to Val**.
15. Sickle cell disease is one of the best-documented genetic diseases in human medicine.
    Did the prediction get it right? Before looking at the solution, think about *what the
    predictor is actually asked to predict*.

<details><summary>Solution</summary>

**a)** HBB is 147 aa (UniProt numbering, with the initiator Met). Sickle cell disease:
Glu to Val, UniProt position 7 = position 6 of the mature beta chain. The haemoglobin
variant is called HbS.

**b)** Validation of the two entries:

| | 4HHB (1984) | 1A01 (1998) |
|---|---|---|
| resolution | 1.74 A | 1.80 A |
| R-work / R-free | 0.135 / not reported | 0.169 / 0.223 |
| clashscore | **142.3** | **3.65** |
| Ramachandran outliers | 1.24 % | 0.00 % |
| sidechain outliers | 9.52 % | 8.70 % |

4HHB has the better resolution and the lower R-work, and is the worse model: a clashscore of
142 means atoms are pushed into each other all over the structure. It was refined in 1984,
before modern geometry restraints, and before R-free existed - an R-work with no R-free cannot
tell you whether the model was over-fitted to the data. **Resolution is an attribute of the
experiment, not a certificate of model quality.** Always read the validation box as well.

4HHB has four protein chains (two alpha, two beta - haemoglobin is an alpha2-beta2 tetramer),
four HEM ligands (the haems carrying the iron that binds oxygen) and water molecules.

**c)** Haemoglobin beta is predicted with very high confidence almost everywhere (average
pLDDT 97): it is a small, compact, all-helical protein with thousands of known homologues.
Only the first and last few residues drop, because chain ends are flexible.

ADRB2 is the opposite case: the seven transmembrane helices are confident, while the long
C-terminal tail and the third intracellular loop are yellow and orange. These regions are not
badly predicted so much as genuinely disordered - they have no single structure to predict.
The PAE plot shows the same thing: low error inside the helical bundle, high error between the
bundle and the tail, meaning the model does not know where the tail sits relative to the rest.

**d)** AlphaMissense scores Glu7Val at **0.22 - "likely benign"**. For the most famous
pathogenic point mutation in human genetics.

This is not a bug, it is the definition of the task. AlphaMissense predicts whether a
substitution **damages the protein molecule**: breaks the fold, destroys the active site,
destabilises it. Position 6 of the beta chain is on the **surface**, far from the haem, and
replacing a glutamate with a valine there leaves the fold perfectly intact - a single HbS
molecule works more or less normally. The disease comes from something the predictor was never
asked about: the new hydrophobic patch on the surface makes deoxygenated molecules **stick to
each other** and polymerise into fibres that deform the red blood cell. It is a pathology of
the assembly, not of the molecule.

Compare: AlphaMissense scores the buried positions of the same protein as pathogenic without
difficulty. The lesson for the rest of the practical: these tools are very good at the question
they were trained on, and silent about every other question. Knowing which is which is your
job, not theirs.

</details>

---

### Optional - the same work in PDBe

The European mirror of the PDB, [PDBe](https://www.ebi.ac.uk/pdbe/), presents the same data
differently and is often easier for sorting and filtering:

- search for `P68871`, then use the facets on the left to filter by resolution and method,
- open 4HHB and look at the **Structure analysis** / quality pages,
- PDBe-KB aggregates everything known about one UniProt entry across all its structures:
  [https://www.ebi.ac.uk/pdbe/pdbe-kb/proteins/P68871](https://www.ebi.ac.uk/pdbe/pdbe-kb/proteins/P68871)
