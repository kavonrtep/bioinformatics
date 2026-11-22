# The case of the Florida dentist

Introduction slides (how to read a phylogenetic tree, and the case): [phylogeny_intro.pdf](./slides/phylogeny_intro.pdf)

This exercise is based on a real incident that occurred in Southern Florida in the 1990s, involving a dentist and a group of patients who claimed to have contracted HIV from their dental practitioner. If this assertion holds true, we would expect the HIV virus isolated from the dentist to be more closely related to the patients' virus than to other 'control' sequences from the wider population. To test this hypothesis, we will compare HIV gene sequences isolated from the dentist, his patients, and the wider population, using these alignments to construct a phylogenetic tree.

We will utilize the *env* gene, which codes for the outer coat of the HIV virus. The *env* sequences, obtained via PCR from the patients,dentist (three samples), control samples and outgroup, are available at the following link: https://raw.githubusercontent.com/kavonrtep/bioinformatics/master/data/phylogenetic/hiv_env_renamed.fna

List of DNA sequences in the file:

Control from Florida area:
- Control_1
- Control_2
- Control_3
- Control_4
- Control_5
- Control_6
- Control_7
- Control_8
- Control_9

Three isolates from the dentist:
- Dentist_s1
- Dentist_s2
- Dentist_s3

Outgroup from Africa:
- isolate_ELI

Patients:
- PatientA
- PatientB
- PatientC
- PatientD
- PatientE
- PatientF
- PatientG
- PatientH

Instructions:
1. Create a multiple sequence alignment (MSA) using the *env* sequences. Use mafft program with option  and `--reorder`:

```shell
mkdir hiv_env 
cd hiv_env
cp ~/Desktop/Bioinformatics/data/phylogenetic/hiv_env_renamed.fna .
mafft --reorder hiv_env_renamed.fna > hiv_env_aligned.fna
```
2. Inspect the MSA file using Jalview program. Inspect end of the alignment to see if all sequences are aligned. Are there any gaps in the alignment at the end of the sequences? Try to identify parts of sequences which should be removed from the alignment. If necessary trim the alignment in Jalview and save it as a new file. Name the trimmed file `hiv_env_aligned_trimmed.fna`.

Optional: calculate NJ tree in Jalview from trimmed and untrimmed alignment. Compare the trees.

3. Calculate the genetic distances between the sequences in the MSA file. Use the distmat program with the following command:

```shell
distmat --help
distmat -sequence hiv_env_aligned.fna -nucmethod 1 -outfile hiv_env_distances.csv
distmat -sequence hiv_env_aligned_trimmed.fna -nucmethod 1 -outfile hiv_env_trimmed_distances.csv
```

4. Import the distance matrix to LibreOffice Calc or Excel and visualize it as a heatmap using conditional formatting. Set conditional formatting to color cells based on value. What do you observe? Evaluate the distances between the dentist, patients, and control sequences and outgroup. What can you infer from the distance matrix?

<details>
<summary>Example of distance matrix and interpretation</summary>

![hiv_distance_matrix](./img/dist_matrix.png)

Interpreting the HIV Distance Matrix

### What the heatmap actually shows

This is a genetic distance matrix. In simple terms: low numbers = high similarity, high numbers = low similarity.
-   **Low values (red/orange):** Recent common ancestor; little time to mutate.
-   **High values (yellow/green):** Long-term independent evolution.
  
###  Interpreting the groups

#### The Outgroup (Isolate\_ELI)

The right-most column is uniform dark green (~55–60).  
This tells us the African isolate is far removed from all Florida samples. Good sanity check—confirms the Florida sequences are all within the same subtype and comparable to each other.

#### Background variation (Controls)

Control\_1–Control\_9 form a yellow block (11–17%).  
This defines the “normal” genetic distance between unrelated HIV cases in Florida. Expect ~12–15% difference when there’s no epidemiological link.

#### The key signal (Dentist vs Patients)

Top-left corner shows the relevant comparisons: Dentist vs Patients A, B, C, E, G.

These values are dramatically lower than background. The chance of seeing distances this small by coincidence is effectively zero. The data support a direct transmission link between the dentist and these patients.

#### The non-linked patients

Patients D, F, and H show distances in the 11–15% range relative to the dentist—indistinguishable from random controls.  
These infections are unrelated to the dentist despite the shared clinic visit.


Overall the matrix supports a coherent transmission cluster: Dentist + Patients A, B, C, E, G 
    
</details>
<hr>


5. Construct a phylogenetic tree using the MSA file. Use the IQ-TREE program, which runs locally. IQ-TREE first selects the substitution model which best fits the input data (ModelFinder), then it calculates the maximum likelihood tree with the selected model.

IQ-TREE is installed in its own conda environment. If the environment does not exist yet (`conda activate iqtree` fails), create it first:

```shell
conda create -n iqtree -y --override-channels -c conda-forge -c bioconda iqtree
```

Calculate the tree from the trimmed alignment (it takes a few seconds):

```shell
conda activate iqtree
iqtree -s hiv_env_aligned_trimmed.fna -alrt 1000
conda deactivate
```

- `-s` - the alignment
- `-alrt 1000` - calculate the support of each branch (SH-aLRT test, 1000 replicates)
- no model is given, so the best model is selected automatically

All output files start with the name of the alignment:
- `hiv_env_aligned_trimmed.fna.iqtree` - the report: the list of tested models, the selected model, the tree drawn as text
- `hiv_env_aligned_trimmed.fna.treefile` - the tree in Newick format
- `hiv_env_aligned_trimmed.fna.log` - the log of the run

Inspect the report (`less hiv_env_aligned_trimmed.fna.iqtree`). Which model was selected? How many models were tested?

<details>
<summary>IQ-TREE model selection - results interpretation</summary>

## Interpreting the model selection (ModelFinder) output

The goal of the model selection is to choose the substitution model that best fits your alignment. IQ-TREE compares many models and picks the one with the lowest BIC (Bayesian Information Criterion). Lower BIC = better fit with fewer parameters. The report also gives AIC and AICc; they often prefer a slightly more complex model than BIC.

The numbers below are from the untrimmed alignment (`hiv_env_aligned.fna`). Your numbers, and possibly the selected model, will differ depending on how you trimmed the alignment.

### What was evaluated

IQ-TREE tested different combinations of:
-   **Substitution model** (e.g., JC, HKY, TN, TPM3u, TVM, GTR) - how many different substitution rates are allowed
-   **Base frequencies** (+F = frequencies counted from the alignment)
-   **Rate variation** across sites (e.g., +G4 = gamma distribution with 4 categories, +I = invariant sites, +R2 = two free rate categories)

It reports the log-likelihood (LogL), AIC, AICc and BIC for each tested model in the section `List of models sorted by BIC scores`.

### What was selected

**Best-fit model according to BIC: TPM3u+F+G4**

Meaning:

-   **TPM3u**: a model with three substitution rates - simpler than GTR (General Time Reversible), the most flexible model, where each of the six substitution types has its own rate.
-   **+F**: base frequencies are taken from the alignment.
-   **+G4 (Gamma rate variation)**: different sites in the alignment evolve at different speeds. Gamma with 4 categories captures this heterogeneity.
-   **Gamma shape alpha:** ~0.83 (low values mean many slow sites and a few fast-evolving sites)

### Why TPM3u+F+G4 was chosen

Looking at the table:

| Model          | LogL     | AIC     | BIC                  |
|----------------|----------|---------|----------------------|
| **TPM3u+F+G4** | -2171.56 | 4433.12 | **4608.36** (lowest) |
| TVM+F+G4       | -2168.11 | 4430.22 | 4613.26              |
| TIM3+F+G4      | -2171.30 | 4434.60 | 4613.74              |
| TPM3u+F+I+G4   | -2171.65 | 4435.29 | 4614.44              |
| GTR+F+G4       | -2167.89 | 4431.78 | 4618.71              |

TPM3u+F+G4 has the **lowest BIC**, meaning it explains the alignment well without unnecessary complexity.
GTR+F+G4 has a slightly better likelihood (LogL), but it needs more parameters, and the improvement is too small to justify them. Models with +I didn't improve the fit either.
Note that all the best models include +G4: rate variation among sites is much more important here than the exact substitution model.

</details>
<hr>

6. Visualize the tree file in Newick format (`hiv_env_aligned_trimmed.fna.treefile`) using Dendroscope program. Alternatively tree can be visualized using web-based tools, e.g. [iTOL](https://itol.embl.de/) or [IcyTree](https://icytree.org/).

7. Use command tool to color dentist, patients, and control sequences in the tree. Use the following command:

```dendroscope
find searchtext='Dentist' target=nodes regex=true;set labelcolor=#AA0000;deselect all; 
find searchtext='Patient' target=nodes regex=true;set labelcolor=#00AA00;deselect all;
find searchtext='Control' target=nodes regex=true;set labelcolor=#0000AA;deselect all;
```
8. Select outgroup and use Edit/reroot on outgroup to root the tree.

9. Answer the following questions:
   - Are the sequences from the dentist more closely related to the patients or the control sequences?
   - What can you infer from the phylogenetic tree about the origin of the HIV sequences in the dentist and patients?
   - Which patients are most likely to have contracted the virus from the dentist if any?
   - Is divergence in control sequences higher than in the dentist and patients?
   - Compare the results with other information about the patients (if available). Do the results make sense in the context of the patients' demographics and epidemiological data?


<details><summary>Example of phylogenetic tree and interpretation</summary>

![hiv_phylogenetic_tree](./img/hiv_tree.png)

#### Understanding the Anatomy of the Tree
- The Horizontal Branch Lengths (Genetic Distance):
   - The length of the horizontal lines represents the number of substitutions per site. 
   - Long Branches: Look at the bottom line leading to isolate_ELI (the African outgroup). It is extremely long. This means the virus has accumulated a massive number of mutations separating it from the Florida cluster. This confirms it is a distant relative. 
   - Short Branches: Look at the cluster containing Dentist_s2, Dentist_s3, and PatientE. The lines are very short. This implies very little evolution has occurred between these samples, suggesting the transmission event happened recently.

- The Edge Values (aLRT Support):
   - The numbers you see at the branching points (nodes) are not distances. They are statistical confidence values (specifically, approximate Likelihood Ratio Test values).
   - Range: The picture above is from the PhyML program, which gives the values from 0 to 1. IQ-TREE gives the same kind of values (SH-aLRT) in percent, from 0 to 100, so 0.923 in the picture corresponds to about 92 in your tree. The exact values in your tree differ a little, because they depend on the trimming of the alignment and on the selected model.
   - Interpretation: An aLRT value tells you: "How much better is this specific branching arrangement compared to other possible arrangements?"
   - Example: Look at the node connecting PatientC and Dentist_s1. The value is 0.923. This means the statistical model is 92.3% confident that these two sequences cluster together to the exclusion of others. Values above 0.7 or 0.8 (70-80 in IQ-TREE) are generally considered "well-supported."

#### The Forensic Conclusion: Monophyly vs. Polyphyly
- The "Dental Clade" (The Monophyletic Group):
   - Follow the branches for the Dentist isolates (Red). You will see that Dentist_s1, s2, and s3 form a tight cluster (a "clade") mixed specifically with Patients A, B, C, E, and G.
   - This is called Monophyly. In forensic terms, this indicates a Single Source of Infection. The virus did not jump randomly; it radiated from a single origin point.


- The "Community Infections" (The Polyphyletic Group):
  - Look at Patients D, F, and H. They are not in the dentist's cluster.
  - Patient H is way up at the top, branching off on their own near Control_8.
  - Patient F is grouped near Control_6.

This visualizes what we saw in the matrix: These patients acquired HIV from the general "background" population in Florida, not from the dentist.

#### Summary
This tree provides strong statistical evidence supporting the "Florida Dentist" hypothesis for specific patients.
Topological Evidence: The grouping of the Dentist with Patients A, B, C, E, and G is distinct from the controls.
Statistical Evidence: The high aLRT values (e.g., 0.923, 0.844, 0.768) confirm that this grouping is not a random artifact of the data.

</details>