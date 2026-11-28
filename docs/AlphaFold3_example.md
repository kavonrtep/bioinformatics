# Bonus - building a signalling complex with AlphaFold 3

Introduction slides: [structure_intro.pdf](./slides/structure_intro.pdf)

### Exercise 10.5 - A GPCR and its partner, step by step

This is the optional, advanced exercise. It goes beyond "fold one protein" to what AlphaFold 3
actually changed: predicting a protein **together with** its partners, its membrane
environment and its chemical modifications - and seeing how the confidence scores react.

**Why this system.** G protein-coupled receptors are the single most important class of drug
targets: roughly a third of all marketed drugs act on them. The beta-2 adrenergic receptor
(ADRB2) is the textbook class A GPCR - it sits in the plasma membrane, responds to adrenaline,
and its structural work was part of the 2012 Nobel Prize in Chemistry. **Beta-arrestin-2**
(ARRB2) is the protein that shuts the receptor down: it binds the activated, **phosphorylated**
receptor, blocks further G protein signalling, and pulls the receptor into the cell.

You will build this up in four steps and watch the two confidence measures at every step:

- **pLDDT** - per-residue local confidence, 0-100.
- **PAE** - predicted aligned error: for each pair of residues, how sure the model is about
  their *relative* position. This is the one that tells you whether an interface is real.

The point is not to believe the structure. It is to learn where the model says *"I know this"*
and where it says *"I have no idea"*.

#### Input

Sequences: [P07550 (ADRB2)](https://www.uniprot.org/uniprotkb/P07550/entry) and
[P32121 (ARRB2)](https://www.uniprot.org/uniprotkb/P32121/entry).

The four models are in the repository, so you do not have to wait for the AlphaFold Server
queue. The PAE plots come from the server's result page and are included below as images.

```bash
ls ~/Desktop/Bioinformatics/data/structural/adrb2*
```

| file | what was predicted |
|---|---|
| `adrb2_model.cif` | the receptor alone |
| `adrb2_membrane_model.cif` | the receptor plus fatty acid molecules as a membrane mimic |
| `adrb2_arrb2_model.cif` | the receptor plus beta-arrestin-2 |
| `adrb2_phospho_arrb2_model.cif` | the same complex, with phosphoserines in the receptor tail |

Open each one in [Mol*](https://molstar.org/viewer/) with **Open Files**, and colour it with
Polymer `...` -> **Set Coloring** -> **Validation** -> **pLDDT Confidence**.

#### Part 1 - Topology first

Before looking at any 3D model, predict the membrane topology from the sequence alone.

1. Submit the ADRB2 sequence to
   [DeepTMHMM](https://services.healthtech.dtu.dk/services/DeepTMHMM-1.0/).
2. Record: how many transmembrane helices, their approximate residue ranges, and which parts
   are predicted inside (cytoplasmic) versus outside (extracellular).

#### Part 2 - The receptor alone

3. Load `adrb2_model.cif`. Find the seven transmembrane helices and compare them with your
   DeepTMHMM ranges.
4. Colour by pLDDT. Which regions are confident and which are not?
5. Look at the PAE plot below. Is the error low inside the helical bundle? What about between
   the bundle and the C-terminal tail?

<details><summary>PAE - ADRB2 alone</summary>

![ADRB2_PAE](./img/ADRB2.png)

</details>

**Questions.** Which parts of this model would you use for a mechanistic argument - say, about
where a drug binds - and which parts only as a cartoon meaning "something flexible is here"?

#### Part 3 - Adding a membrane mimic

AlphaFold 3 takes ligands as well as sequences. Fatty acids were added here to imitate the
lipid bilayer.

<details><summary>How the job was set up</summary>

![ADRB2_membrane](./img/ADRB2_membrane.png)

</details>

6. Load `adrb2_membrane_model.cif`. Where do the fatty acids end up relative to the receptor?
7. Does the position of the TM helices change compared with Part 2? Does the confidence?

<details><summary>PAE - ADRB2 with fatty acids</summary>

![ADRB2_fatty_acids_PAE](./img/ADRB2_membrane_results.png)

</details>

#### Part 4 - The complex

8. Load `adrb2_arrb2_model.cif`. Where does arrestin touch the receptor - the C-terminal tail,
   the intracellular loops, both?
9. Colour by pLDDT, then study the PAE plot in three parts: within ADRB2, within ARRB2, and
   **between** them. A complex can have two beautifully predicted partners and a meaningless
   interface - the off-diagonal block is what tells you.

<details><summary>PAE - ADRB2 + ARRB2</summary>

![ADRB2_ARRB2_PAE](./img/ADRB2_ARRB2.png)

</details>

#### Part 5 - Phosphorylation changes the answer

In the cell, arrestin binds only after kinases phosphorylate the receptor tail. AlphaFold 3
can take modified residues as input, so several serines in the ADRB2 tail were submitted as
phosphoserines.

![Phosphorylation_input](./img/ADRB2_ARRB2_phosph.png)

10. Load `adrb2_phospho_arrb2_model.cif`. Find the phosphorylated residues (in Mol* they are
    in the **Non-standard** component, or search the sequence panel for SEP).
11. Are they at the interface with arrestin?
12. Compare with Part 4: did the arrangement of the two proteins change? Did the confidence of
    the interface change?

<details><summary>PAE - phosphorylated complex</summary>

![ADRB2_phosph_ARRB2_PAE](./img/ADRB2_ARRB2_phosph_results.png)

</details>

<details><summary>What to take away</summary>

- The transmembrane bundle is predicted with high confidence in every version - it is a rigid,
  well-conserved fold with an enormous number of homologues.
- The C-terminal tail and the third intracellular loop stay low-confidence throughout. They
  are genuinely disordered in the free receptor. Low pLDDT here is information, not failure.
- Adding fatty acids does not magically create a membrane: it gives the hydrophobic belt
  something to sit against, but the receptor fold was already right. Be careful not to
  over-interpret a "membrane" that is really a handful of lipid-like molecules.
- In a complex, read the **off-diagonal block** of the PAE plot. High confidence within each
  protein plus high error between them means the model has placed two good structures next to
  each other arbitrarily.
- Phosphorylation is the biologically decisive detail, and it is exactly the kind of input
  that only the newest generation of predictors accepts. Whether the model reproduces the
  bipartite interface known from experiments - core plus phosphorylated tail - is the real
  test of this exercise.
- Nothing here is an experiment. Every statement above is a hypothesis generated in minutes,
  which is precisely what makes these tools useful and dangerous at the same time.

</details>
