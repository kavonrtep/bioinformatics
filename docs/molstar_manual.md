# Mol* — a step-by-step manual

A step-by-step guide to Mol*, the molecular viewer built into the Protein Data Bank, PDBe and
the AlphaFold database. Work through it from the top and you will have used everything the
program is normally used for; or jump to the one section you need - each starts by loading its
own structure and assumes nothing from the others except the basics in section 1. Every menu
path here was checked by clicking it.

- Viewer: [https://molstar.org/viewer/](https://molstar.org/viewer/) — nothing to install
- Official docs: [https://molstar.org/viewer-docs/](https://molstar.org/viewer-docs/)
- The exercises you hand in are in [molstar.md](./molstar.md); this manual is the how-to

**About versions.** Written against **Mol\* 5.13**, which is printed in the log line at the
bottom of the window. This program is reorganised often. If a menu path here does not match
what you see, the words are almost always still there one level up or down — look for the
same words rather than for the same place. The three-panel shape of the program does not
change.

**Structures used.** `1UBQ`, `4HHB`, `1HSG`, `1BL8`, `4AKE` + `1AKE`, AlphaFold `P68871`,
`6M0J`, `1CWP`. All load straight from the viewer; nothing needs downloading.

---

## 0. The interface

![The Mol* window with 1UBQ loaded](./img/molstar/p1-interface.png)

| where | what it is for |
|---|---|
| **Centre** | the 3D canvas — the structure itself |
| **Top strip** | the sequence of one chain, linked to the picture |
| **Left panel** | getting data in. The house icon at its top-left switches between **Home** (loading) and the **State Tree** (everything currently loaded) |
| **Right panel** (*Structure Tools*) | what you see: **Structure**, **Measurements**, **Quick Styles**, **Components**, **Superposition** (only with two structures loaded), **Export**. It is a scroll box, and it is taller than the window — scroll it, or fold a section away by clicking its heading |
| **Icon strip** right of the canvas | camera, screenshot, settings — and at the bottom an arrow that turns on **selection mode** |

Mouse, in the canvas:

| action | result |
|---|---|
| left-drag | rotate |
| right-drag | pan (slide) |
| scroll | zoom |
| click a residue in the sequence strip | focus and fly the camera to it |
| click empty space | clear the focus |

The two controls you will use constantly are the **eye** on a component row (hide without
deleting) and the **`...`** button on a component row (*Actions*, where almost everything
lives).

> **Lost the molecule?** Everybody does, several times an hour. The camera icon in the right
> icon strip opens a small menu: **Reset Zoom** puts it back. Note that the icon's own tooltip
> is also "Reset Zoom" and clicking the icon only opens the menu — you then have to click the
> entry. The second entry, **Orient Axes**, lays the molecule's long axis flat across the
> screen, which is how you get a clean axial view of anything symmetrical without hand-turning
> it.

---

## 1. First contact — loading a structure

Structure: **1UBQ**, ubiquitin, 76 residues.

1. Open [https://molstar.org/viewer/](https://molstar.org/viewer/).
2. In the left panel, open **Download Structure**.
3. **Source** is a button carrying the name of the current source (`PDB`). Leave it on `PDB`.
4. Type `1ubq` into the **PDB Id(s)** field and press **Apply**.

It arrives in under a second, drawn as a **cartoon**: a ribbon through the backbone, shaped by
the secondary structure. One helix, one sheet.

> Shortcuts for later: `molstar.org/viewer/?pdb=1ubq` loads it directly, and **Open Files**
> just below loads a `.pdb` or `.cif` from your own disk. From an RCSB entry page you reach the
> same viewer through **Explore in 3D**.

5. Practise the three movements until they are automatic — left-drag, right-drag, scroll. A
   structure you cannot turn is a structure you cannot read.
6. Use the camera icon → **Reset Zoom** to recover.

### The sequence strip

7. Move the mouse slowly along the sequence at the top. The residue under the cursor lights up
   in 3D, with its name and number in the bottom-right corner of the canvas.
8. Click **LYS 48**. The camera flies to it. (Lysine 48 is where the next ubiquitin is attached
   when a cell tags a protein for destruction.)
9. Click empty canvas to let go.

![Lys 48 clicked in the sequence strip](./img/molstar/p1-sequence-panel.png)

This strip is how you find things. Never hunt for a residue by eye: find it in the sequence and
let the program show you where it is.

### Three ways to draw the same atoms

In the right panel, **Quick Styles** has buttons that restyle everything at once. Click each
and look:

| | |
|---|---|
| ![Spacefill](./img/molstar/p1-spacefill.png) | **Spacefill** — every atom at its real size. This is much closer to what a protein actually is: there is no empty space inside it. |
| ![Surface](./img/molstar/p1-surface.png) | **Surface** — the boundary a water molecule could roll over. This is the shape another molecule sees. |
| ![Cartoon](./img/molstar/p1-cartoon.png) | **Cartoon** — a ribbon that does not exist at all. It is a diagram, and the only one of the three in which you can see how the protein is built. |

The red blobs in the first two are the crystal waters, drawn at their real size along with
everything else. Section 2 shows how to get rid of them.

None of them is the right one. Choosing between them on purpose is the next section.

---

## 2. Components, representations and colour

Structure: **4HHB**, haemoglobin — four chains, four haems, and some things that are not
protein at all.

1. Load `4hhb` (Download Structure → Source `PDB` → `4hhb` → Apply).
2. In the right panel, fold the **Structure** section away by clicking its heading. On a small
   screen the lower component rows are below the bottom of the window until you do.
3. Look at **Components**. The entry has been split up: **Polymer** (the protein), **Ligand**
   (everything bound to it that is not protein), **Water**, **Ion**.
4. Click the **eye** on **Water**. Hundreds of water molecules disappear — they were really
   there in the crystal, and they are almost always in your way.
5. Click the **eye** on **Ion**. Watch what vanishes: two phosphate ions in the middle of the
   tetramer, which help control how tightly haemoglobin holds oxygen.

![4HHB with water and ions hidden](./img/molstar/p2-components.png)

Hiding is not deleting. The eye's tooltip flips between *Hide component* and *Show component*;
the bin next to it does delete.

6. Now the other way round: hide **Polymer**.

![The four haem groups alone](./img/molstar/p2-haems.png)

Four flat rings, each with an iron in the middle, at the corners of the molecule. Those four
irons are what oxygen binds to. The protein does not carry oxygen; it carries these, and makes
them cooperate. Show the polymer again.

### The Actions menu

Every component row has a **`...`** button. This is the one menu you have to remember.

7. **Polymer** → `...` → **Set Coloring** → **Chain Property** → **Polymer Chain Id**.

![Coloured by chain](./img/molstar/p2-chain-id.png)

Four colours, four chains: two α opposite each other, two β likewise, with a two-fold symmetry.
One molecule made of four separate chains — and that arrangement is what makes cooperative
oxygen binding possible.

> **Set Coloring opens with the current theme's category already expanded.** For 4HHB that is
> **Chain Property**, so clicking that heading *collapses* it. If the entry you want is already
> visible, click it; only click a category heading when its list is shut.

### Colour answers a question

Each colouring answers one question, so pick the one that matches yours. Same menu:

8. **Set Coloring** → **Residue Property** → **Secondary Structure**. Helices everywhere and
   not one β strand: haemoglobin is the classic all-α globin fold.
9. **Set Coloring** → **Residue Property** → **Hydrophobicity**. Green is greasy, red is
   water-loving. The green is buried inside each subunit and squeezed between subunits; the
   surface is polar. That is the hydrophobic effect — the single force that folds proteins —
   and here it is, measured.
10. In the same menu, **Add Representation** → **Molecular Surface**, then pick
    **Hydrophobicity** once more so the new surface carries the same colours.

![Hydrophobicity on a surface](./img/molstar/p2-hydrophobicity.png)

This is what the outside world sees: almost no green at all.

> **Why not `Quick Styles > Surface`?** Because it throws the component list away and replaces
> it with a single `All — Molecular Surface` coloured by chain. Adding a *representation* to one
> component, as above, leaves the other components alone. Likewise `Quick Styles > Cartoon`
> rebuilds every component from its preset, so anything you added — a surface, spacefill
> haems — goes with it.

### Two representations in one picture

11. **Quick Styles** → **Cartoon** to get back to a plain ribbon (the hidden water stays
    hidden).
12. **Ligand** row → `...` → **Add Representation** → **Spacefill**. Use the entry *inside the
    menu*, not the `Spacefill` button in Quick Styles, which would restyle everything.

![Cartoon protein, spacefill haems](./img/molstar/p2-cartoon-spacefill.png)

Thin ribbon, solid ligand: the standard figure in every structural paper you will read, and you
have just built one.

### Export

13. **Quick Styles** → **Illustrative** flattens the lighting into a textbook drawing — useful
    when a figure has to survive being printed in black and white. The **Default** button in the
    *Apply Style* row puts the lighting back; the **Default** in the *Apply Representation* row
    above it would rebuild the components and lose your spacefill haems.
14. Click the **camera icon** in the right icon strip for **Screenshot / State**. It shows a
    live preview and offers **Copy** and **Download**, a **Resolution** (`Viewport` or a fixed
    size), **Format**, a transparent background and an **Axes** switch. Turn the axes off for a
    figure, pick a resolution larger than the window, and press **Download**.

![The Screenshot / State panel](./img/molstar/p2-export.png)

This is how a figure gets from here into your report — not with a screenshot of your whole
desktop.

---

## 3. Selections — finding something specific

Structure: **1HSG**, HIV protease with the inhibitor indinavir. Two identical chains, and a
drug somewhere inside.

1. Load `1hsg`, hide **Water**, and colour the polymer by chain
   (`Polymer ... > Set Coloring > Chain Property > Polymer Chain Id`).
2. Find the drug: it is the **Ligand** component. Click its eye off and on to flash its
   position — right in the middle, in a tunnel between the two chains.
3. **Ligand** → `...` → **Add Representation** → **Spacefill**, then click the row's **label**
   (*Ligand. Click to focus.*) to zoom to it.

![Indinavir in spacefill](./img/molstar/p3-ligand.png)

Indinavir was not found by luck. It was designed to fit this pocket, in a structure like the one
on your screen — the textbook case of structure-based drug design.

### Selection mode

4. Click the **arrow icon** at the bottom of the right icon strip (*Toggle Selection Mode*). A
   toolbar appears above the canvas.
5. At its left end is **Picking Level**: when you click, what gets picked — one atom, one
   residue, a whole chain? It already reads `Residue`.
6. Click the drug in the 3D view. It changes to the selection colour.

![Selection mode, ligand selected](./img/molstar/p3-selection-mode.png)

Nothing about the structure has changed. You have told the program *this is what I mean*.

> Clicks mean different things in the two modes. Most confused five minutes with this program
> start with having forgotten which mode you are in.

### What is touching it

7. With the ligand selected: **Add/Union Selection** → **Manipulate Selection** →
   **Surrounding Residues (5 Å) of Selection**. The selection grows from 45 atoms to the ligand
   plus 43 residues. (5 Å is roughly the distance over which atoms feel each other.)
8. Click the cube icon, *Create Component of Selection with Representation*. A small form opens
   over the canvas: click the representation field (`< Create Later >`), choose **Ball & Stick**,
   then **Create Component**.
9. Hide the **Polymer** component.

![The binding site as ball & stick](./img/molstar/p3-binding-site.png)

That is the binding site: forty-odd residues from both chains wrapped around one small molecule.
(In the picture they are still *selected*, which is why they are all one green; clear the
selection, as in the next step, and the new component is coloured by chain, so you can see which
residues come from which half of the dimer.)
Every one of them is a position where a mutation could stop the drug binding — and resistance
mutations in treated patients land exactly here.

> **Surrounding Residues keeps the chain it grew from.** If you grow from a whole chain and want
> only the *other* chain's contacts, click that chain a second time to take it back out, and
> then use **Intersect Selection** → **Type** → **Protein** to drop the waters, ions and sugars
> that are also within 5 Å. Section 7 does exactly this.

### The catalytic residues

10. Show the **Polymer** again, then empty the selection:
    **Remove/Subtract Selection** → **All**.
11. In the sequence strip, click residue **25** of chain A, then use the **Chain** dropdown to
    switch to **B** and click **25** again. Both are aspartates, and together they are the
    catalytic machinery: they activate a water molecule, and that water cuts the peptide bond.
12. With just those two selected, click the **brush** icon (*Apply Theme to Selection*), pick a
    colour and press **Apply Theme**.

![The catalytic aspartate dyad](./img/molstar/p3-catalytic-dyad.png)

The two of them face each other at the bottom of the tunnel, with the drug lying across them.
Indinavir does not switch the enzyme off chemically. It sits in the doorway.

> Step 10 matters: both aspartates are already inside the 5 Å shell, and in selection mode a
> second click on an already-selected residue *de*selects it.

### Measure something

A measurement is built from the current selection, which therefore has to hold exactly the two
atoms you want.

13. Empty the selection (**Remove/Subtract Selection** → **All**).
14. Set **Picking Level** to **Atom/Coarse Element**.
15. Click one carboxyl oxygen of a catalytic Asp, and one atom of the ligand. Two atoms, no
    more.
16. Right panel → **Measurements** → **Add** → **Distance (top 2 selection items)**.

![A distance measurement](./img/molstar/p3-distance.png)

The number appears in the picture and in the **Measurements** list — in the figure above, 5.45 Å
from the ligand's C15 to OD2 of the aspartate. Use it with care: the number is exact and the
structure is a model, so a tenth of an ångström means nothing. What it is good for is the scale
of things — under 4 Å is an interaction, 10 Å apart is nothing to do with each other.

### Clear up

17. **Remove/Subtract Selection** → **All**, then turn selection mode off.

> ⚠ **Do not confuse two neighbouring controls.** **Remove/Subtract Selection** unselects.
> **Remove/subtract Selection from all Components** *deletes the selected atoms from your
> components* — it destroys the picture you just built. The names differ by four words.

---

## 4. Surfaces — is a channel really a hole?

Structure: **1BL8**, the KcsA potassium channel. Four identical chains around a central axis;
the structure that explained how a cell moves potassium at almost the speed of diffusion while
refusing the smaller sodium ion. Its authors got the Nobel Prize.

1. Load `1bl8`, hide **Water**, colour the polymer by **Polymer Chain Id**.
2. Camera icon → **Orient Axes**, then a quarter turn, until you are looking down the four-fold
   axis.

![1BL8 down the four-fold axis](./img/molstar/p4-pore-cartoon.png)

The symmetry is obvious — and in the middle there is apparently a hole.

3. **Ion** → `...` → **Add Representation** → **Spacefill**. Turn back to a side view.

![Potassium ions in single file](./img/molstar/p4-ions.png)

The potassium ions are not scattered at random: they sit in single file along the axis, evenly
spaced, in the narrow part near the top. That stack is the **selectivity filter**. Each ion sits
in a cage of backbone oxygens placed at exactly the distance a potassium ion likes — and at the
wrong distance for sodium, which therefore stays in the water outside. The channel does not
measure size. It offers a better seat.

### The cartoon lies

4. Back to the axial view. **Polymer** → `...` → **Add Representation** → **Molecular Surface**
   (a second representation of the Polymer, so the ions are left alone). It takes a second or
   two to compute. Adding a representation does not move the camera, so the surface appears in
   the same view.

![The same view with a surface](./img/molstar/p4-pore-surface.png)

The opening is a narrow pore, barely wider than the ions, and for most of its length it is not
open at all. **A cartoon shows you the backbone; it cannot show you space.** If you want to know
whether something fits, you need a surface. A surprising number of wrong statements about
proteins come from believing there is room where there is none.

5. **Polymer** → `...` → **Set Coloring** → **Residue Property** → **Hydrophobicity**. It
   colours both of the component's representations at once. Turn side-on.

![The hydrophobic belt](./img/molstar/p4-membrane-belt.png)

Green is greasy, orange and red are water-loving. A broad green band covers the middle of the
molecule, and the polar orange-red surface is at the ends — most obviously the extracellular
face at the top, around the selectivity filter. That green band is the part inside the lipid
bilayer, about 30 Å of it, which is the thickness of a membrane. No membrane was in the crystal. The protein is simply shaped like something that belongs in one — compare
haemoglobin in section 2, which had almost no greasy surface anywhere.

6. Finally, hide the **Polymer** with its eye. Both the cartoon and the surface go, leaving the
   ions. Hiding does not re-frame the camera, so zoom in.

There they are, in single file, inside a protein whose surface you have just seen is closed
around them. The channel is not a pipe with ions floating down it; it is a sequence of tight
seats, and an ion crosses by hopping from one to the next.

Three pictures of one structure, saying three different things: the cartoon says how it is
built, the surface says what fits, and taking the protein away says what is inside it.

---

## 5. Comparing two structures

Structures: **4AKE** and **1AKE** — adenylate kinase, the same enzyme from two different
experiments.

1. Load `4ake`. Then load `1ake` as well (Home → Download Structure again).
2. Hide **Water** *after both are in*. With two structures the Components section merges its
   rows — the header reads `Components 2 structures` and one `Water` row covers both.

![Two structures, each in its own frame](./img/molstar/p5-two-structures.png)

They land in different places, because each structure arrives in the coordinate frame of its own
crystal. (4AKE's asymmetric unit holds two copies of the chain, so you see three cartoons.) That
is normal, and it is the first thing to fix when you compare anything.

3. Right panel → **Superposition**. Its four tabs are **Chains**, **TM-align**, **UniProt**,
   **Atoms** — four ways to decide which atom matches which.
4. Press **UniProt**.

![After Superposition > UniProt](./img/molstar/p5-superposed.png)

> **The Superposition section does not exist when only one structure is loaded.** Students look
> for it, do not find it, and conclude the viewer is broken.
>
> **Chains is not a one-click button.** It superposes the chains you have *selected*, so you
> first go into selection mode and pick one chain in each structure. Use it when the two files
> are different proteins, or when you care about one domain. Here both files are the same
> enzyme, so UniProt — which matches residues by their database numbering — is enough.

5. Read the log line at the bottom: `Superposed 2 structures with avg. RMSD 7.13 Å`. RMSD is the
   average distance between matched atoms after the best possible fit. Under ~1 Å means "the same
   structure". This is several ångströms, so something has genuinely moved.

### What moved

6. Flip between them: hide one, show it, hide the other. Do this with the **eye on each
   structure's own row in the State Tree** (left panel, house icon), because the single
   `Polymer` row on the right now drives both structures at once. In the tree, flip the
   `Polymer` child rather than the root node — the root takes the hidden water back with it.

Most of the two structures lie exactly on top of each other: the core of the enzyme has not
moved at all. But two lobes have swung a long way, closing like a hand. This is not experimental
noise and not two different proteins. It is one enzyme in two states — open and waiting, closed
and working.

7. Show what the closed form has that the open one does not: only 1AKE has a **Ligand** row, so
   the merged Components list points at the right structure by itself. **Ligand** → `...` →
   **Add Representation** → **Spacefill**.

![1AKE with its ligand](./img/molstar/p5-lid-closed.png)

That is AP5A, a laboratory molecule built to look like ATP and AMP joined together — a substrate
the enzyme can hold but cannot release. So the story the two structures tell together is: open
until the substrates arrive, then the lids close over them, the reaction happens in a sealed
pocket away from water, and the lids open again. Neither structure says that on its own. The
comparison does.

> **One warning about RMSD.** It is a single average over the whole molecule, so a large value
> can mean that everything is slightly different, or — as here — that almost everything is
> identical and one part moved a lot. Those are completely different biological statements and
> the number does not distinguish them. Always look at the superposition, not only at the value:
> down in the core the two cartoons are a single line, and they only come apart at the lids.

---

## 6. Predicted models

Structure: AlphaFold DB **P68871**, the β chain of human haemoglobin — plus **4HHB** again.

1. In **Download Structure**, click the **Source** button (it currently reads `PDB`) and choose
   **AlphaFold DB**. The id field's placeholder changes from `PDB Id(s)` to `ID(s)`: the
   identifier is now a UniProt accession, not a four-character PDB code.
2. Type `P68871` and press **Apply**.

![AF-P68871 coloured by pLDDT](./img/molstar/p6-plddt.png)

What arrives was never measured. No crystal, no experiment: a neural network read the sequence
and predicted where every atom goes. Notice that it arrives already coloured, and that colouring
is the most important thing on the screen.

### pLDDT

The colour is **pLDDT**, the model's confidence in itself, residue by residue, from 0 to 100:

| colour | pLDDT | what it means |
|---|---|---|
| dark blue | > 90 | as sure as the network ever gets |
| light blue | 70–90 | confident |
| yellow | 50–70 | treat the shape as a cartoon, not as geometry |
| orange | < 50 | the model has no idea — and often the real protein has no fixed shape there either |

Here almost the whole chain is dark blue: a small protein the network has seen thousands of
relatives of. Only the first few residues fade through light blue into yellow. Chain ends are
floppy, and the model is right to be less sure there.

3. The setting lives where every other colouring lives: **Polymer** → `...` → **Set Coloring**
   → **Validation** → **pLDDT Confidence**.

![Set Coloring > Validation > pLDDT Confidence](./img/molstar/p6-set-coloring.png)

You only get that entry for predicted models. An experimental structure offers **Geometry
Quality** and **Density Fit** instead, because for a measured structure the question is
different.

### Is it right?

4. Put **Source** back to `PDB`, load `4hhb` as well.
5. Right panel → **Superposition** → **UniProt**. (It handles the fact that the crystal
   structure has four chains and starts counting in a different place.)

![The prediction superposed on 4HHB](./img/molstar/p6-af-vs-crystal.png)

The log line reports about **0.5 Å**. The prediction is as close to the crystal structure as two
crystal structures of the same protein usually are to each other, and what difference there is
sits at the chain ends — exactly where the model said it was unsure. The confidence score was
telling the truth.

### What is missing

6. Compare them one at a time. With two structures loaded, use the **State Tree** eyes: the eye
   on `Assembly 1` hides the crystal structure, the eye on `AF-P68871-F1` hides the prediction.

The prediction: one chain, and nothing else. The experiment: four chains, four haems, four iron
atoms, two phosphate ions.

![4HHB alone, with its haems, irons and phosphates](./img/molstar/p6-what-is-missing.png)

Haemoglobin without haem does not carry oxygen. Haemoglobin as a single chain does not
cooperate, and cooperativity is the entire reason it works as a transport protein. Everything
this molecule is famous for lives in the parts the prediction does not contain.

> **The working rule.** Before you use a predicted model for anything: colour it by confidence
> and look. Use the blue parts for arguments about shape and contacts. Treat yellow and orange
> as a note saying *something flexible is here*. And ask what is not in the file at all —
> partners, ligands, metals, sugars, membranes. A prediction gives you a fold. It does not give
> you a working molecule, and it will never tell you what it left out.

---

## 7. Interfaces, glycans and very big things

Structures: **6M0J** (ACE2 with the SARS-CoV-2 spike receptor-binding domain) and **1CWP**
(cowpea chlorotic mottle virus).

1. Load `6m0j`, hide **Water**, colour the polymer by **Polymer Chain Id**.

![6M0J](./img/molstar/p7-6m0j.png)

Two proteins from two different organisms, caught holding on to each other. The larger one is
ACE2, an enzyme on the surface of cells in your airway; the smaller one is the part of the spike
protein that grabs it. Published in March 2020 — most of the vaccines in your arm were designed
against the protein on your screen.

### Which residues actually touch?

2. Turn on selection mode and set **Picking Level** to **Chain**.
3. Click any residue of the ACE2 chain in the sequence strip. The toolbar reads
   `1 Chain Selected`.
4. **Add/Union Selection** → **Manipulate Selection** → **Surrounding Residues (5 Å) of
   Selection**.
5. That query keeps the chain it grew from, so click the same chain again to take it back out.
6. **Intersect Selection** → **Type** → **Protein**, to drop the waters, ions and sugars that
   are also within 5 Å. Twenty-one residues of the spike are left.
7. **Create Component of Selection with Representation** → **Ball & Stick** → **Create
   Component**, then click the new `Custom Selection` row to focus on it.

![The contact residues](./img/molstar/p7-contacts.png)

That small patch is the whole interaction: a couple of dozen residues out of two proteins with
several hundred each, a flat unspectacular surface held together by a handful of hydrogen bonds
and a salt bridge or two. Every variant of this virus you heard named on the news differed by a
few mutations, many of them in that patch.

### The sugars

6M0J has no **Ligand** component. The sugars are a **Carbohydrate** component of their own.

8. **Carbohydrate** → `...` → **Add Representation** → **Spacefill**, then reset the zoom.

![The glycans](./img/molstar/p7-glycans.png)

These branched things are glycans — sugar chains the host cell attaches to the protein after it
is made, and they are in the structure because they were really there. Two lessons. First, the
protein you see in a cartoon is not the protein a cell sees: much of the real surface is sugar.
Second, this is how viruses hide — the immune system largely ignores host-made sugar, so a glycan
over an epitope is a shield, and an antibody raised against a region buried under one will fail.
That is exactly the check the epitope homework asks you to make.

### One very large thing

9. Open a fresh viewer and load `1cwp`. Give it a few seconds.
10. In the right panel under **Structure**, open **Asm Id**. It is set to
    `1: Complete Icosahedral Assembly`, and the alternatives are listed. Close it again without
    choosing — every choice rebuilds all 227 040 elements.

![1CWP, the complete capsid](./img/molstar/p7-capsid.png)

The file itself contains only a few chains. What you are seeing is the **biological assembly** —
the arrangement the crystal symmetry says the real particle has — built for you by the viewer:
360 chains on screen. This is a complete virus particle, the container that carries the genome
from one plant cell to the next, built from one protein repeated. Nothing in the cell designed
that symmetry; it falls out of identical pieces fitting together in the only way they can.

Same program, same buttons: 76 residues in section 1 and a whole capsid here. Turning it will be
slow on a lab machine — that is your graphics card, not a mistake.

---

## Appendix A — things that will waste your time

Collected from actually doing all of the above.

| symptom | what is going on |
|---|---|
| A component row you want is not in the panel | The right panel is a scroll box and is taller than the window. Fold the **Structure** section away, or scroll the panel. |
| You click something in a menu and nothing happens | The **Actions** menu has its own scroll box (~300 px). Scroll *inside the menu*. |
| **Set Coloring**: clicking a category hides the list | That category was already expanded, because it holds the colouring in use. Click the entry you want directly. |
| The surface you added disappeared | You pressed a **Quick Styles** button. `Cartoon`, `Spacefill` and `Surface` rebuild every component from its preset and discard added representations. |
| `Quick Styles > Surface` merged everything into one row | It replaces the component list with a single `All — Molecular Surface`. To keep your components, use `... > Add Representation > Molecular Surface` instead. |
| There is no **Superposition** section | It only appears with two or more structures loaded. |
| **Superposition > Chains** does nothing | It superposes the chains you have selected. Select one chain in each structure first, or use **UniProt**. |
| Hiding **Polymer** on the right hides both structures | With two structures the Components rows are merged. Use the per-structure eyes in the **State Tree** (left panel, house icon). |
| Hiding a node in the State Tree brought the water back | You flipped the root node. Flip its `Polymer` child instead. |
| A click in the 3D view selects instead of focusing | You are in selection mode. The arrow at the bottom of the icon strip turns it off. |
| Clicking an already-selected residue unselects it | That is what a second click does in selection mode. Empty the selection first with **Remove/Subtract Selection → All**. |
| **Measurements > Add** gives the wrong distance | A measurement is built from the current selection, which must hold exactly the two atoms. Empty the selection, set **Picking Level** to **Atom/Coarse Element**, then pick two atoms. |
| Half your structure vanished and will not come back | You used **Remove/subtract Selection from all Components**, which deletes atoms, not **Remove/Subtract Selection**, which unselects. Reload. |
| The camera icon does nothing | It opens a menu; you then have to click **Reset Zoom** in it. |
| You cannot find "lay flat" | It is **Orient Axes**, the second entry of that same camera menu. |

## Appendix B — the paths worth memorising

```
load                Download Structure > Source > Id(s) > Apply
hide something      Components > <row> > eye
colour              Components > <row> > ... > Set Coloring > <category> > <theme>
add a style         Components > <row> > ... > Add Representation > <representation>
restyle everything  Quick Styles > Cartoon | Spacefill | Surface | Illustrative
select              (arrow icon) > Picking Level > click in 3D or in the sequence
grow a selection    Add/Union Selection > Manipulate Selection > Surrounding Residues (5 Å)
narrow a selection  Intersect Selection > Type > Protein
selection -> parts  Create Component of Selection with Representation > <style> > Create
clear a selection   Remove/Subtract Selection > All        (NOT "...from all Components")
measure             Measurements > Add > Distance (top 2 selection items)
compare             Superposition > UniProt   (two structures loaded)
re-frame            (camera icon) > Reset Zoom | Orient Axes
export a figure     (camera icon, right strip) > Screenshot / State > Download
```

Everything in this manual is one of those twelve lines. The rest is knowing which question you
are asking.
