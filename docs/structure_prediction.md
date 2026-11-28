# Predicting a structure yourself

Introduction slides: [structure_intro.pdf](./slides/structure_intro.pdf)

In 2020 there were about 170 000 experimental structures in the PDB and about 200 million
known protein sequences. That gap is what structure prediction closed. Three generations of
methods are in use today, and they are not the same thing:

| method | what it needs | typical time | what it is good for |
|---|---|---|---|
| **AlphaFold 2 / ColabFold** | the sequence **plus a multiple alignment of its homologues** (MSA), which has to be built first | minutes | the standard for single proteins |
| **ESMFold** | the sequence alone - a protein language model replaces the MSA | **seconds** | fast screening, proteins with few known relatives |
| **AlphaFold 3 / Boltz / Chai** | sequences plus ligands, ions, DNA/RNA, modifications | minutes to hours | complexes, drugs, post-translational modifications |

In this exercise you run the fastest one yourself, from the terminal, with no account and no
queue, and then you check how good its answer actually is.

---

### Exercise 10.3 - Fold a protein, then test the model

#### a) Fold it

ESM Atlas offers ESMFold as a public endpoint: you send a sequence, you get a PDB file back.
No registration, no login. The limit is about 400 residues per request.

```bash
cd
mkdir -p structure_prediction
cd structure_prediction
cp ~/Desktop/Bioinformatics/data/structural/hbb_human.fasta .

# the sequence as one line, without the FASTA header
SEQ=$(grep -v '>' hbb_human.fasta | tr -d '\n')
echo "${#SEQ} residues"

curl -X POST --data-binary "$SEQ" \
     https://api.esmatlas.com/foldSequence/v1/pdb/ > hbb_esmfold.pdb

head -3 hbb_esmfold.pdb
grep -c '^ATOM' hbb_esmfold.pdb
```

1. How long did it take? Compare that with the months of work behind a crystal structure like
   4HHB.
2. ESMFold writes its confidence (pLDDT) into the **B-factor** column of the PDB file, the
   same place AlphaFold uses. Look at the range of values:

```bash
awk '$1=="ATOM" && substr($0,13,4)==" CA " {print substr($0,61,6)}' hbb_esmfold.pdb | sort -n | sed -n '1p;$p'
```

   AlphaFold writes pLDDT from 0 to 100. What scale does this file use? Why does that matter
   when you open it in a viewer?

> If the server is busy or offline, a model made the same way is ready in
> `~/Desktop/Bioinformatics/data/structural/hbb_esmfold_reference.pdb`.

#### b) Is the model any good?

You now have three versions of the same protein: your prediction, the AlphaFold DB model, and
an experimental structure.

3. Open [Mol*](https://molstar.org/viewer/) and load all three:
   - **Open Files** -> your `hbb_esmfold.pdb`
   - **Download Structure**, Source **AlphaFold DB**, Id `P68871`
   - **Download Structure**, Source **PDB**, Id `4hhb`
4. In the **Superposition** section click **UniProt** (it matches residues through their
   UniProt numbering, which handles the fact that 4HHB has four chains and starts counting at
   the mature protein).
5. Read the RMSD values from the log line at the bottom. Which pair is closest?
6. Colour each model by its own confidence: component `...` -> **Set Coloring** ->
   **Validation** -> **pLDDT Confidence**. Where is each model least sure, and do the three
   structures really differ there?
7. Look at what the predictions do **not** contain. 4HHB has four chains, four haems and two
   ions. What did you get from the sequence alone?

#### c) Search by shape, not by letters

Sequences drift much faster than folds do. Two proteins can have almost no detectable sequence
similarity and still be built the same way - and that is invisible to BLAST.
[Foldseek](https://search.foldseek.com/search) searches structures the way BLAST searches
sequences, and it is fast enough to scan the whole AlphaFold database in seconds.

8. Go to [https://search.foldseek.com/search](https://search.foldseek.com/search).
9. Delete the example in the input box and **UPLOAD PDB** -> your `hbb_esmfold.pdb`.
10. Open **Databases & search settings**. Leave `AlphaFold/Swiss-Prot` and `PDB100` ticked
    (you may untick the big metagenomic databases to make it faster) and press **SEARCH**.
11. Look at the result table. The top hits are haemoglobins, as expected. Now sort or scroll
    down to the hits with **low sequence identity** (the *Seq. Id.* column) and look at what
    organisms they come from.
12. Find the hits from **plants** - look for *leghemoglobin* in the hit descriptions. What
    sequence identity do they have with human haemoglobin? Would you have found them with a
    BLAST search?
13. Last question: what does a plant need a haemoglobin for?

#### d) Where to run the real thing

ESMFold is the fast, no-account option. When you need an AlphaFold-quality model, or a complex
with ligands, these are the services you would use:

- **AlphaFold Server** - [https://alphafoldserver.com/](https://alphafoldserver.com/) -
  AlphaFold 3, free for non-commercial use, needs a Google account, about 20-30 jobs per day,
  up to 5 000 tokens per job. The only free way to model complexes with ligands, ions, DNA/RNA
  and modifications. This is what produced the models used in exercises 10.4 and 10.5.
- **Foldify** - [https://foldify.cloud.e-infra.cz/](https://foldify.cloud.e-infra.cz/) -
  the Czech national infrastructure (CERIT-SC / e-INFRA CZ) running AlphaFold 2, AlphaFold 3,
  ColabFold, OmegaFold and ESMFold behind one web form, with Mol* built in. Login through
  e-INFRA CZ AAI with a MetaCentrum account; AlphaFold 3 needs an extra group request.
  Worth knowing about for your own project work.
- **ColabFold** - AlphaFold 2 with fast MSA generation, runs on a free Google Colab GPU.

<details><summary>Solution</summary>

**a)** The prediction takes **a few seconds**. 4HHB took Perutz and colleagues the better part
of a research career (the first haemoglobin structure took over 20 years; the 1.74 A version
is a later refinement).

The ESMFold file stores pLDDT on a **0 to 1** scale (roughly 0.72 to 0.97 for this protein),
whereas AlphaFold files use **0 to 100**. A viewer that expects the AlphaFold convention will
colour an ESMFold model as if every residue were "very low confidence". When you see a model
that is uniformly orange, check the scale before you conclude that the prediction failed.

**b)** All three structures are essentially the same (CA RMSD):

| | value |
|---|---|
| ESMFold vs AlphaFold DB | ~0.3 A |
| AlphaFold DB vs 4HHB chain B | ~0.5 A |
| ESMFold vs 4HHB chain B | ~0.6 A |

Haemoglobin is the easy case: a small, rigid, all-helical protein with tens of thousands of
known homologues. ESMFold without any alignment is as good here as AlphaFold with one. Do not
generalise from this - for proteins with few relatives, or for anything flexible, the gap
between the methods is much larger.

Both predictions give you **one chain, no haem, no ions**. The biological unit is an
alpha2-beta2 tetramer with four haems, and cooperative oxygen binding is a property of that
assembly: it cannot be read off a single predicted chain. A model is a hypothesis about a
fold, not a picture of a working molecule.

**c)** The search returns roughly a thousand hits in Swiss-Prot and as many in the PDB. Beside
the vertebrate haemoglobins you get insect, worm, bacterial and plant globins. The plant
**leghemoglobins** - yellow lupin `AF-P02240` at 19 %, broad bean `AF-P02232` at 20 %, and
soybean in the PDB hits (`1FSL`, `1BIN`) at about 19 % - match at **17-20 % sequence
identity** with E-values around 10^-3, while the fold matches along the whole length. At 17 % identity in a 145-residue protein, a sequence search is in the twilight
zone - you would most likely dismiss such a hit as noise, and BLAST may not report it at all.
The structure makes the relationship obvious.

Leghemoglobin is the protein that makes the inside of a legume root nodule pink. It binds oxygen in
the nodule and keeps the free oxygen concentration low enough for the nitrogenase of the
symbiotic rhizobia, which is destroyed by oxygen, to keep working. Same fold, same haem, same
trick with oxygen - a completely different job, in a kingdom that separated from ours more
than a billion years ago. (It is also the protein that gives the Impossible Burger its
"bleeding" meat flavour, produced in yeast.)

</details>
