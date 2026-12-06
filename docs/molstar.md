# Mol* viewer

Introduction slides: [structure_intro.pdf](./slides/structure_intro.pdf)

Mol* (pronounced "molstar") is the molecular viewer that runs in a browser with no
installation. It is the default 3D viewer of both [RCSB PDB](https://www.rcsb.org/) and
[PDBe](https://www.ebi.ac.uk/pdbe/), and it is also what AlphaFold DB and most prediction
servers use to show you their results. Learning it once pays off everywhere.

- Standalone viewer: [https://molstar.org/viewer/](https://molstar.org/viewer/)
- **Step-by-step manual for this course: [molstar_manual.md](./molstar_manual.md)** - every
  menu path used below, with screenshots, and a list of the things that reliably confuse people
- Official documentation: [https://molstar.org/viewer-docs/](https://molstar.org/viewer-docs/)

*The instructions below were checked against Mol\* 5.13. The version is printed in the log
line at the bottom of the window. If a menu looks different, the shape of the interface -
left panel loads data, right panel controls what you see - is still the same.*

## The interface

| part | what it does |
|---|---|
| **Centre** (3D canvas) | the structure. Left-drag = rotate, right-drag = pan, scroll = zoom |
| **Top** (sequence panel) | the sequence of the selected chain; hover highlights a residue in 3D, click zooms to it |
| **Left panel** | loads data. The house icon at its top-left switches between **Home** (loading) and the **State Tree** (everything currently loaded) |
| **Right panel** (*Structure Tools*) | **Components** (Polymer, Ligand, Water, Ion - each with an eye to hide it, a bin to delete it and a `...` *Actions* menu), **Quick Styles**, **Measurements**, **Superposition**, **Export** |
| **Icon strip** right of the canvas | reset camera, screenshot, settings, and the arrow at the bottom = **selection mode** |

Loading a structure: in the left panel under **Download Structure**, choose the **Source**
(PDB, AlphaFold DB, SWISS-MODEL, URL, ...), type the identifier into **Id(s)** and press
**Apply**. Local files go through **Open Files** just below. There are also direct links:
[molstar.org/viewer/?pdb=4hhb](https://molstar.org/viewer/?pdb=4hhb) and
[molstar.org/viewer/?afdb=P68871](https://molstar.org/viewer/?afdb=P68871).

> From an RCSB entry page you reach the same viewer through **Explore in 3D** in the left
> column of the Structure Summary page (*Structure*, *Sequence Annotations*,
> *Validation Report*, *Ligand Interaction*).

---

### Exercise 10.2 - Looking at haemoglobin

#### a) Getting around

1. Open [https://molstar.org/viewer/](https://molstar.org/viewer/) and load PDB entry `4HHB`
   (Download Structure, Source `PDB`, Id `4hhb`, Apply).
2. Try it out: rotate with the left button, pan with the right button, zoom with the wheel.
   Find the **Reset Camera** icon (the circular arrow, top right of the canvas) and use it.
3. Hover over a residue in the sequence panel at the top - it lights up in 3D, and its name
   and number appear at the bottom right of the canvas. Click it: the view zooms in.
4. Click somewhere empty in the 3D view to clear the focus.
5. In the **Components** list on the right, click the eye next to **Water** to hide the water
   molecules, then next to **Ion**. Which ions are in this structure?
6. Hide **Polymer** so only the ligands remain. How many haem groups are there, and how are
   they arranged? Switch the polymer back on.

#### b) Colouring by property

The `...` button of a component (*Actions*) is where almost everything happens:
**Add Representation**, **Set Coloring**, **Modify by Selection**.

7. On the **Polymer** component: `...` -> **Set Coloring** -> **Chain Property** ->
   **Polymer Chain Id**. You now see the four chains of the tetramer in four colours.
8. Change it to **Set Coloring** -> **Residue Property** -> **Secondary Structure**.
   Haemoglobin is an all-alpha protein - do you see any beta strands at all?
9. Change it to **Residue Property** -> **Hydrophobicity** (green = hydrophobic,
   red = hydrophilic). Where are the hydrophobic residues: on the surface or inside?
10. Try **Residue Property** -> **Accessible Surface Area**. Compare with the previous
    picture: are the two answers related?

![img3.png](../data/img3.png)

#### c) The sickle cell position

11. In the sequence panel, use the **Chain** drop-down at the top to switch to a **beta**
    chain (chain B). Remember from exercise 10.1: the sickle cell mutation is Glu at position
    **6** in PDB numbering.
12. Click residue **GLU 6** in the sequence panel. Where does it sit - buried in the core, or
    on the outside of the molecule?
13. Switch on **selection mode** (the arrow icon at the bottom of the icon strip), set the
    granularity drop-down to **Residue**, and click Glu 6 in the 3D view. With the residue
    selected, use the selection toolbar at the top to give it its own representation
    (the cube icon -> **Ball & Stick**) and a colour (the brush icon).

![img1.png](../data/img1.png)
![img2.png](../data/img2.png)

14. Now picture a valine there instead - a small, greasy side chain on the surface of a
    protein that is present in red blood cells at a concentration of about 330 g/l. That is
    the entire molecular basis of sickle cell disease.

#### d) Experimental structure versus prediction

15. Keep 4HHB loaded. Go back to **Home** (house icon, top left), set **Source** to
    **AlphaFold DB**, type `P69905` (haemoglobin **alpha**) into Id(s) and press **Apply**.
    The model loads coloured by pLDDT - dark blue is very high confidence.
16. A new **Superposition** section appeared in the right panel. Click **UniProt**:
    Mol* matches the two structures by their UniProt residue numbering and superposes them.
17. Read the bottom log line: what RMSD did it report? (RMSD = root mean square deviation,
    the average distance between matched atoms after the best possible fit. Below ~1 A for a
    small protein means "the same structure".)
18. On the AlphaFold model (in the **State Tree** on the left: `AF-P69905-F1` -> Model ->
    Polymer), set the colouring back and forth between pLDDT and something else:
    `...` -> **Set Coloring** -> **Validation** -> **pLDDT Confidence**. This entry only
    exists for predicted models - experimental structures offer *Geometry Quality* and
    *Density Fit* instead.
19. Where do the two structures differ most? Is that where the model said it was unsure?

#### e) Make one good figure

20. Clean up: hide water and ions, keep the polymer as **Cartoon**, keep the haems as
    **Ball & Stick** or **Spacefill** in a contrasting colour.
21. Try the **Quick Styles** buttons in the right panel (*Default*, *Cartoon*, *Spacefill*,
    *Surface*, and *Illustrative*). *Illustrative* gives the flat, textbook-like look.
22. Open the settings icon in the right icon strip to adjust background and lighting.
23. Export the picture with the **Screenshot / State** icon (camera, in the right icon strip).
    Save it - you will need a figure like this for the homework.

![img4.png](../data/img4.png)
![img5.png](../data/img5.png)
![img6.png](../data/img6.png)

<details><summary>Solution</summary>

**a)** 4HHB contains two phosphate ions (PO4) besides the four haems; the four haem groups sit
in four separate pockets, one per chain, roughly at the corners of the tetramer.

**b)** The hydrophobic residues are concentrated in the interior of each subunit and at the
interfaces between subunits; the surface is mostly polar and charged. This is the hydrophobic
effect, and it is why the two colourings (hydrophobicity and accessible surface area) look
like photographic negatives of each other. Secondary structure colouring shows helices only -
haemoglobin is the classic all-alpha globin fold, with no beta sheet at all.

**c)** Glu 6 of the beta chain is fully surface-exposed, on the outside of the molecule, far
from the haem. Nothing about the single molecule looks broken when it becomes Val - which is
exactly why AlphaMissense called it benign in exercise 10.1, and why the disease mechanism is
polymerisation between molecules rather than loss of function within one.

**d)** Superposing the AlphaFold model of the alpha chain on 4HHB gives an RMSD of about
**0.3 A** - the prediction is as close to the crystal structure as two crystal structures of
the same protein typically are from each other. The differences that remain are at the chain
termini, which is where pLDDT is lowest. Note what the prediction does *not* give you: there
is one chain, not the alpha2-beta2 tetramer, and there is no haem - and without the haem,
haemoglobin does not transport anything. A prediction gives you a fold, not a functioning
molecule.

</details>

---

## Optional exercises

Do these if you finish early, or at home.

### Hydrophobicity of a membrane protein

Load PDB `5ZTY` (human cannabinoid receptor CB2) and colour the polymer by hydrophobicity.
Can you see the belt of hydrophobic residues that sits in the lipid bilayer? Compare with
haemoglobin, a soluble protein. Look at the **Ligand** component as well - not everything in
it is biology. Which of those molecules do you think the cell actually has?

### Side chains and helical geometry

Load PDB `1DXZ` (M2 transmembrane segment of the nicotinic acetylcholine receptor). Find
Met 243 in the sequence panel and click it: Mol* shows the side chains within 5 A. An alpha
helix has 3.6 residues per turn, so the residues "one turn away" are about 4 apart in
sequence - which residues are they, and do they really come out next to Met 243 in space?

### Molecular surfaces - is a channel really a hole?

Load PDB `2YMK`, the dermcidin channel - an antimicrobial peptide from human sweat that kills
bacteria by punching a hole in their membrane.

- How many helices form the channel? (Check the **Asm Id** in the right panel under
  *Structure*: the file itself holds fewer chains than the particle does.)
- Colour by hydrophobicity and look down the central axis. Do the non-polar residues point
  into the channel or out of it?
- The cartoon makes the channel look empty. Add a real surface: Polymer `...` ->
  **Add Representation** -> **Molecular Surface**, and colour that by hydrophobicity too.
  Is the channel still open?
- What are the ions in this structure, and where do they sit?

### Non-covalent interactions

Load PDB `2BEG` (amyloid-beta fibril). Choose chain A in the sequence panel and click Asp 23.
Which residue does its side chain interact with, and in which chain? Are the beta strands
parallel or antiparallel?

### A publication figure: the leucine zipper

Load PDB `1DGC` (GCN4 bZIP transcription factor bound to DNA). The leucine zipper is the
coiled coil where two helices pack together through a stripe of leucines.

- Hide water and ions; protein as Cartoon, DNA as Molecular Surface.
- In selection mode with granularity **Residue**, select the Leu, Ile and Val residues of both
  helices, give them a **Ball & Stick** or **Spacefill** representation and a uniform colour
  (yellow works well).
- Turn the structure until you look along the coiled coil and the hydrophobic core is visible.
- Adjust lighting, then export the picture.

---

<details><summary>Solutions to the optional exercises</summary>

**Hydrophobicity of a membrane protein (5ZTY).** Yes - the seven-helix bundle has a broad green
band around its middle, roughly 30 A tall, with polar (red) surfaces above and below it. That is
the part inside the bilayer, and haemoglobin has nothing like it: a soluble protein buries its
greasy residues instead of showing them.

Two things in this file are not biology. The entity is called *"G protein coupled receptor, T4
lysozyme, G protein coupled receptor"*: the third intracellular loop has been replaced by T4
lysozyme, a trick that makes receptors crystallise. The extra globular domain sticking out of the
side is therefore not part of CB2, and it has no hydrophobic belt. The **Ligand** component holds
the designed antagonist (AM10257) together with oleic acid, monoolein, PEG, HEPES and sulfate -
the lipid and detergent the protein was crystallised in. Only the antagonist and the lipids mean
anything, and the lipids only because they mark where the membrane was.

**Side chains and helical geometry (1DXZ).** The entry is 20 NMR models of one 32-residue peptide,
numbered **236-267** as in the full receptor, with the helix running from about 241 to 263. The
residues that come out beside Met 243 in space are the ones three and four apart in sequence -
Gly 240 and Glu 241 on one side, Ser 246 and Ile 247 on the other - not its sequence neighbours
242 and 244, which point roughly 100 and 200 degrees around the helix. That is what 3.6 residues
per turn means: i, i+3, i+4 and i+7 share a face of the helix, and a helix therefore has
*stripes* of chemistry along it rather than patches. The next exercise is that idea again, in a
protein where it does something.

**Molecular surfaces - is a channel really a hole? (2YMK).** **Six** helices. The file itself
holds three chains; the viewer loads *Assembly 1*, which is the hexamer the crystal symmetry
implies - three antiparallel pairs of peptides. (Check **Structure > Asm Id**: both ASM_1 and
ASM_2 are offered.)

The non-polar residues point **outwards**, into the lipid, and the lining of the channel is polar
and charged - the opposite way round from a soluble protein, and the reason the thing conducts
ions at all. The surface confirms there is a real lumen running the length of the bundle, much
narrower than the cartoon suggests but continuous - unlike the potassium channel `1BL8` in
section 4 of [molstar_manual.md](./molstar_manual.md), whose filter is closed except for the ions
sitting in it. Dermcidin kills bacteria
exactly this way: a hole in the membrane that lets ions leak out.

The ions are **twelve zinc ions**, sitting at the contacts between the peptides. They are not
cargo - they hold the assembly together, and the structure was crystallised from zinc acetate
for that reason.

**Non-covalent interactions (2BEG).** The carboxylate of Asp 23 pairs with the amino group of
**Lys 28 of the *next* chain**, at about 2.5-2.7 A: chain A to chain B, B to C, C to D, D to E. It
is an *intermolecular* salt bridge, one of the contacts that staple consecutive molecules into a
fibril, and it is not visible at all if you look at a single chain.

The strands are **parallel and in register**: all five chains run the same way, and equivalent
Ca atoms of neighbouring chains sit 4.5 A apart - the spacing of a beta sheet. Note also what is
*not* in the model: only residues 17-42 of the 42-residue peptide, because the N-terminal third
has no fixed structure in the fibril.

**A publication figure: the leucine zipper (1DGC).** This one is marked on the picture, not on an
answer. What the picture should show: the two helices crossing at a shallow angle over the DNA,
the leucines (and the valines and isoleucines with them) drawn as spheres or sticks in one colour,
forming a single stripe down the interface, with every seventh residue in the same position - that
is the heptad repeat, and it is why the motif is called a zipper. Looking down the coiled-coil
axis, the side chains of one helix pack into the gaps of the other.

The DNA is a 19-mer ATF/CREB site, and the basic halves of the two helices grip it in the major
groove from opposite sides, which is where the "scissor grip" name comes from. A good figure makes
three things readable at once: the coiled coil, the hydrophobic stripe holding it together, and
the two arms reaching down onto the DNA.

</details>
