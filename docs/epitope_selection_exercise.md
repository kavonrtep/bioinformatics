# Homework - choosing an epitope on a viral glycoprotein

Introduction slides: [structure_intro.pdf](./slides/structure_intro.pdf)

### Exercise 10.4 - Where would you aim an antibody?

**Scenario.** A new strain of Nipah virus has emerged. Nipah is a henipavirus with a case
fatality rate between 40 and 75 %, it jumps from fruit bats to humans, and there is no
licensed human vaccine. Your team has the sequence of its **attachment glycoprotein G** - the
protein on the surface of the virion that binds the receptor on the host cell - and needs to
pick a region against which to raise a neutralising antibody or build a peptide vaccine.

No experimental structure is assumed to exist for this strain, so you work from a prediction.

**This is the assessed homework.** What you hand in is listed at the end.

#### Data

The whole exercise runs in a web browser - nothing has to be installed, and it does not matter
whether you are on Windows, macOS or Linux.

On a lab machine the files are in the repository you cloned:

```bash
ls ~/Desktop/Bioinformatics/data/structural/
```

Working from a browser, download them from the repository instead. Each link opens the file on
GitHub; use the **Download raw file** button (the ⤓ icon above the file) to save it:

| file | what it is | needed for |
|---|---|---|
| [`nipah_g_model.cif`](../data/structural/nipah_g_model.cif) | AlphaFold 3 model, mmCIF | Mol\* (steps 1-5) |
| [`nipah_g_model.pdb`](../data/structural/nipah_g_model.pdb) | the same model in PDB format | DiscoTope (step 8) |
| [`nipah_g_glycosylated_model.cif`](../data/structural/nipah_g_glycosylated_model.cif) | the same protein modelled **with its N-glycans** | the glycan shield (step 12) |
| [`nipah_g_glycoprotein.fasta`](../data/structural/nipah_g_glycoprotein.fasta) | the sequence, 602 aa | also printed below, so you can just copy it |

**The sequence.** The web tools below (AIUPred, NetNGlyc, and the AlphaFold Server if you repeat
the prediction) want it pasted into a box, so here it is. Hover over the block and use the copy
button in its top-right corner - that gives you the FASTA header and all 602 residues:

```
>NIPAV_GLYCOPROTEIN Nipah virus attachment glycoprotein G
MPAENKKVRFENTTSDKGKIPSKVIKSYYGTMDIKKINEGLLDSKILSAFNTVIALLGSI
VIIVMNIMIIQNYTRSTDNQAVIKDALQGIQQQIKGLADKIGTEIGPKVSLIDTSSTITI
PANIGLLGSKISQSTASINENVNEKCKFTLPPLKIHECNISCPNPLPFREYRPQTEGVSN
LVGLPNNICLQKTSNQILKPKLISYTLPVVGQSGTCITDPLLAMDEGYFAYSHLERIGSC
SRGVSKQRIIGVGEVLDRGDEVPSLFMTNVWTPPNPNTVYHCSAVYNNEFYYVLCAVSTV
GDPILNSTYWSGSLMMTRLAVKPKSNGGGYNQHQLALRSIEKGRYDKVMPYGPSGIKQGD
TLYFPAVGFLVRTEFKYNDSNCPITKCQYSKPENCRLSMGIRPNSHYILRSGLLKYNLSD
GENPKVVFIEISDQRLSIGSPSKIYDSLGQPVFYQASFSWDTMIKFGDVLTVNPLVVNWR
NNTVISRPGQSQCPRFNTCPEICWEGVYNDAFLIDRINWISAGVFLDSNQTAENPVFTVF
KDNEILYRAQLASEDTNAQKTITNCFLLKNKIWCISLVEIYDTGDNVIRPKLFAVKIPEQ
CT
```

Some servers refuse a sequence with a header line, and some refuse one without. If a tool
complains, try it the other way round. The residue numbering used throughout this exercise
counts from **M = 1** at the start of that sequence.

> These models were made on the [AlphaFold Server](https://alphafoldserver.com/) for this
> course. If you want to repeat the prediction yourself, paste the sequence above there
> (Google account needed, minutes to hours depending on the queue). AlphaFold Server returns
> mmCIF; tools that insist on PDB format can be fed through the converter at
> [project-gemmi.github.io/wasm/convert/cif2pdb.html](https://project-gemmi.github.io/wasm/convert/cif2pdb.html).

#### 1. Read the model before you trust it

1. Open [Mol*](https://molstar.org/viewer/) and load `nipah_g_model.cif` through **Open Files**
   in the left panel (the file you downloaded above - Mol\* reads it from your disk, nothing is
   uploaded anywhere). If you are new to Mol\*, [molstar_manual.md](./molstar_manual.md) walks
   through every menu used here.
2. Colour it by confidence: Polymer `...` -> **Set Coloring** -> **Validation** ->
   **pLDDT Confidence**.
3. Describe the model in two sentences: which part is a well-packed globular domain, and which
   part is a long, low-confidence region? Roughly where is the boundary?
4. Nipah G is a **type II membrane protein**: a short cytoplasmic tail, one transmembrane
   helix, a stalk, and then the globular head that binds the receptor. Which of these can you
   recognise in the model, and which parts does the model not really know?
5. An antibody in the bloodstream can only reach part of this protein. Which part?

#### 2. Disorder - the same question from the sequence side

Low pLDDT often means the region has no fixed structure at all, rather than that the predictor
failed. Check this independently.

6. Go to [AIUPred](https://aiupred.elte.hu/) and paste the sequence from the box above
   (use the **AIUPred** disorder prediction).
7. Mark the regions that rise above the 0.5 threshold. Do they coincide with the orange and
   yellow parts of the AlphaFold model?

#### 3. Pick candidate epitopes

Guidelines - best to worst structural targets for a **linear peptide** epitope:

- **Flexible loops and turns are the best targets.** They are exposed, and a synthetic peptide
  in solution is flexible too, so it mimics the native shape.
- **Demand surface exposure.** The side chains must point into the solvent. In Mol* you can
  check this directly: `...` -> **Set Coloring** -> **Residue Property** ->
  **Accessible Surface Area**.
- **Prefer hydrophilic and charged stretches** (S, T, N, Q, D, E, K, R). Long hydrophobic
  stretches (L, V, I, F, W) mean buried.
- **Helices are risky.** A short peptide cut out of a helix usually loses the helix in solution
  and the antibody then fails to recognise the real protein.
- **Avoid beta strands.** A strand taken out of its sheet has nothing to pair with; it
  collapses or aggregates.
- **Protruding beats flat.** Antibodies bind bumps better than plains.
- **Length: 10-20 residues**, 15 is a good default.

![epitope](./img/epitope.png)

8. Use [DiscoTope 3.0](https://services.healthtech.dtu.dk/services/DiscoTope-3.0/) to predict
   B-cell epitopes from the 3D structure. Upload [`nipah_g_model.pdb`](../data/structural/nipah_g_model.pdb)
   (the PDB file, not the mmCIF - DiscoTope will not take `.cif`), run it, inspect the
   coloured 3D model and download the results (a zip with a CSV of per-residue scores).
   (If the DTU server is busy, the same tool runs at
   [biolib.com/DTU/DiscoTope-3](https://biolib.com/DTU/DiscoTope-3/).)
9. Shortlist two or three candidate regions of 10-20 residues that are **high-scoring**,
   **surface-exposed** and **in the part of the protein an antibody can actually reach**.

#### 4. The glycan shield

A perfect epitope is useless if it is buried under sugar. Viruses exploit this: HIV, influenza
and the henipaviruses all coat their surface proteins with host-made glycans, which the immune
system largely ignores as "self".

10. Run [NetNGlyc](https://services.healthtech.dtu.dk/services/NetNGlyc-1.0/) on the sequence -
    paste the same text from the box above. It looks for the **N-X-S/T** sequon (X is anything
    but proline) and scores how likely each one is to be used.
11. List the predicted sites. Do any of them fall inside your candidate epitopes - or within
    about 10-15 residues of them, close enough for the glycan to cover them?
12. Load [`nipah_g_glycosylated_model.cif`](../data/structural/nipah_g_glycosylated_model.cif)
    in Mol\* - this is the same protein modelled together
    with its sugars. Look at how much of the surface they bury. Does your epitope survive?
13. If it does not, go back and choose another one.

#### 5. What to hand in

A single document (PDF or Markdown), about one page plus figures:

1. **Your chosen epitope**: residue range and the one-letter sequence.
2. **One figure from Mol\***, showing the epitope highlighted on the surface of the model
   (cartoon or surface representation, epitope in a contrasting colour, exported with the
   screenshot button).
3. **Your justification**, half a page, that answers:
   - why this region is reachable by an antibody at all,
   - what its secondary structure is, and why that is or is not a problem for a peptide,
   - its DiscoTope score and surface exposure,
   - why it is not glycosylated,
   - how confident the model is in that part of the structure (pLDDT), and what that means for
     how much you believe your own choice.
4. **One sentence** on the biggest weakness of this whole analysis.

<details><summary>Hints and what a good answer contains</summary>

**The model.** Mean pLDDT is about 81, but it is not evenly distributed: everything up to
roughly residue 210 is below 70 - and large parts of it below 50 - while the C-terminal
globular head is predicted with high confidence. That low-confidence N-terminal part is the
cytoplasmic tail, the transmembrane helix and the stalk. The stalk is a coiled coil that only
exists when four copies of the protein assemble; modelled as a single chain in a vacuum, it has
nothing to coil against, so the predictor has little to say about it. This is a good example of
low pLDDT meaning *"this is not a structure on its own"* rather than *"the method failed"*.

**Which part an antibody can reach.** Only the head. The cytoplasmic tail is inside the
virion, the transmembrane helix is in the membrane. An epitope chosen in the first ~200
residues would be worthless - and it would also be the part of the model you trust least. Both
arguments point the same way, which is a good sign.

**Glycosylation.** The sequence contains **eight N-X-S/T sequons**, at N12, N72, N159, N306,
N378, N417, N481 and N529. The first three are in the tail and stalk; the five in the head -
**306, 378, 417, 481, 529** - are the ones that matter for your choice. NetNGlyc will give each
a score; treat a predicted site as occupied unless you have evidence otherwise, and keep your
epitope well clear of it, because the glycan is much bigger than the asparagine it hangs from.

**A good answer** is not identified by which loop it picks - several defensible choices exist.
It is identified by the reasoning: the region is in the head, it is exposed, it is a loop
rather than an isolated strand, it is away from the sequons, it is in a part of the model with
decent pLDDT, and the student says so with the evidence next to each claim.

**The weakness to notice.** Everything here rests on a single predicted model of a single
chain, scored by a tool (DiscoTope) that was itself trained on predicted structures. The real
protein is a tetramer on a crowded membrane, carrying real glycans, and the antibody has to
bind *that*. Nothing in this pipeline was validated by an experiment - which is why the next
step in a real project is to make the peptide and test it.

</details>
