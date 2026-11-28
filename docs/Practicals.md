# Week 1 - Dotplots and pairwise alignments

Data for practicals are located in html ~/Desktop/Bioinformatics. To update data run in terminal:

```bash
cd ~/Desktop/Bioinformatics
git pull
```
## Dotplots
- [Dotplot Trainer](https://kavonrtep.github.io/games/dotplot.html) - interactive dotplot demo (repeats, inversions, indels)
- [Dotplot Quiz](https://kavonrtep.github.io/games/dotplot-quiz.html) - self-assessment
- [FASTA format](./data_formats.md/#fasta-fa-fna-faa-fasta)
  - [FASTA format - warm-up](./sequence_alignment.md/#fasta-format---warm-up)
- [Sequence self-comparison](./sequence_alignment.md/#dotplots)
  - [Exercise 1.1](./sequence_alignment.md/#exercise-11---simple-self-comparison-using-dotplot)
  - [Exercise 1.2](./sequence_alignment.md/#exercise-12---identification-of-repetitive-motifs-using-dotplot)
  
- Whole genome comparison
  - [Exercise 1.10](./sequence_alignment.md/#exercise-110---whole-genome-comparison-with-gepard-program)
  - [Exercise 1.11](./sequence_alignment.md/#exercise-111---comparison-of-three-related-bacteriophage-genomes)

- Optional exercises
  - Using dotter on protein sequences
    - [Exercise 1.4](./sequence_alignment.md/#exercise-14---comparison-of-her-proteins-using-dotplot)
    - [Exercise 1.5](./sequence_alignment.md/#exercise-15---comparison-of-hox-proteins-using-dotplot)
  - Compare two or more sequences
    - [Exercise 1.8](./sequence_alignment.md/#exercise-18---identifying-overlaps-and-creating-a-sequence-assembly-using-dot-plots)
    - [Exercise 1.9](./sequence_alignment.md/#exercise-19---compare-two-genomic-regions-with-dotter)

# Week 2 
❗Before doing exercises run:

```bash
cd ~/Desktop/Bioinformatics
git pull
```
## Recap of dotplot
 - [Excercise A1](./extra_tasks.md#exercise-a1)

## Dotplots - cont.
- Compare two or more sequences
  - [Exercise 1.3](./sequence_alignment.md/#exercise-13---comparison-of-sequences-with-insertions-deletions-inversions)

## Demos
- [Global alignment demo](https://kavonrtep.github.io/games/needleman-wunsch.html)
- [Local alignment demo](https://kavonrtep.github.io/games/smith-waterman.html)
- [MSA workbench](https://kavonrtep.github.io/games/msa.html)

## Pairwise sequence alignment
- [Exercise 2.2 - Pairwise alignment using NCBI blast](./sequence_alignment.md/#exercise-22---pairwise-alignment-using-ncbi-blast)


## Multiple sequence alignment
- [Exercise 3.1 - Cyclin-dependent kinase](./sequence_alignment.md/#exercise-31---multiple-sequence-alignment---cyclin-dependent-kinase)
  - [Motif hunt - what can the alignment tell us?](./sequence_alignment.md/#motif-hunt---what-can-the-alignment-tell-us-that-a-single-sequence-cannot)
- [Exercise 3.9 - Is this mutation dangerous? Predicting the effect of p53 variants](./sequence_alignment.md/#exercise-39---is-this-mutation-dangerous-predicting-the-effect-of-p53-variants-from-msa)
- [Exercise 3.3 - Alignment of protein isoforms, alignment editing](./sequence_alignment.md/#exercise-33---alignment-of-protein-isoforms-alignment-editing)


# Week 3

Introduction slides for exercises A2, 3.6 and 3.8: [week3_intro.pdf](./slides/week3_intro.pdf)

## Dotplot, local and global alignment
  - [Excercise A2](./extra_tasks.md#exercise-a2)

## Multiple sequence alignment - cont.
- [Exercise 3.2 - Multiple alignment from HSPB8 proteins](./sequence_alignment.md/#exercise-32---multiple-alignment-from-hspb8-proteins)
- [Exercise 3.6 - Identification of catalytic triad residues in serine proteases](./sequence_alignment.md/#exercise-36---identification-of-catalytic-triad-residues-in-serine-proteases)
- [Exercise 3.8 - Alignment-Based Primer Design](./sequence_alignment.md/#exercise-38---alignment-based-primer-design)
- [Exercise 3.5 - MSA of globins proteins](./sequence_alignment.md/#exercise-35---msa-of-globins-proteins)


# Week 4

Introduction slides for the BLAST exercises 1.7-1.11: [week4_intro.pdf](./slides/week4_intro.pdf),
for exercise 3.7: [globins_intro.pdf](./slides/globins_intro.pdf)

## Multiple sequence alignment - cont.

- [Exercise 3.7 - Identification of Bacterial Homologs of Human Neuroglobin and Analysis of Heme-Binding Pocket Conservation](./sequence_alignment.md/#exercise-37---identification-of-bacterial-homologs-of-human-neuroglobin-and-analysis-of-heme-binding-pocket-conservation)

## NCBI BLAST

### Using BLAST from NCBI web interface
- [Exercise 1.1 - BLASTN - NCBI web interface](./blast_search.md/#exercise-11---blastn---ncbi-web-interface)
- [Exercise 1.2 - BLASTP - NCBI web interface](./blast_search.md/#exercise-12---blastp---ncbi-web-interface)
- [Exercise 1.3 - BLASTX - NCBI web interface](./blast_search.md/#exercise-13---blastx---ncbi-web-interface)
- [Exercise 1.6 - Identification of species using NCBI BLAST](./blast_search.md/#exercise-16---identification-of-species-using-ncbi-blast)
- [Exercise 1.4 - Identification of coding sequence using BLASTX](./blast_search.md/#exercise-14---identification-of-coding-sequence-using-blastx-vs-blastn)
- [Exercise 1.7 - Identification of mutations in gyrA gene](./blast_search.md/#exercise-17---identification-of-mutations-in-gyra-gene)
- [Exercise 1.8 - Spread of the colistin resistance gene mcr-1](./blast_search.md/#exercise-18---spread-of-the-colistin-resistance-gene-mcr-1)
- [Exercise 1.9 - Where did SARS-CoV-2 come from?](./blast_search.md/#exercise-19---where-did-sars-cov-2-come-from)
- [Exercise 1.10 - Syncytin: a viral gene that makes the placenta](./blast_search.md/#exercise-110---syncytin-a-viral-gene-that-makes-the-placenta)
- [Exercise 1.11 - Is my genome assembly contaminated?](./blast_search.md/#exercise-111---is-my-genome-assembly-contaminated)

If the NCBI BLAST service is not available, each of the exercises 1.7-1.11 has
a *Backup* section with an alternative web service, local BLAST commands and
pre-computed results.


# Week 5 (Oct. 26)
## Genome assembly
Introduction slides for Exercise 3 (weeks 5-7): [assembly_intro.pdf](./slides/assembly_intro.pdf)

- [Exercise 3 - Genome assembly of MRSA from Illumina and Nanopore reads](./sequence_assembly.md#exercise-3---genome-assembly-of-mrsa-from-illumina-and-nanopore-reads)
  - [Installation of the conda environments](./sequence_assembly.md#installation-of-the-conda-environments)
  - [Part 1 - Assembly from short Illumina reads](./sequence_assembly.md#part-1---assembly-from-short-illumina-reads)

# Week 6 (Nov 2)
## Genome assembly - cont.
- [Exercise 3 - Part 2 - Assembly from long Nanopore reads](./sequence_assembly.md#part-2---assembly-from-long-nanopore-reads)

### Using BLAST from command line
 - [Exercise 2.1](./blast_search.md/#exercise-21)
 - [Exercise 2.2](./blast_search.md/#exercise-22---extract-hits-from-database-and-create-alignment-with-query)

# Week 7 (Nov 9)

## Genome assembly - cont.
- [Exercise 3 - Part 3 - What makes USA300 a dangerous pathogen?](./sequence_assembly.md#part-3---what-makes-usa300-a-dangerous-pathogen)

### Using Galaxy platform
 - [Introduction to Galaxy](./Introduction_to_Galaxy.md)

# Week 8 (Nov 16)

- [ChIP-seq - where are the centromeres of pea chromosome 6?](./chip_seq_cenh3.md) - local analysis: mapping, broad CENH3 domains, satellite DNA, dotplots
  - Introduction slides: [chipseq_cenh3_intro.pdf](./slides/chipseq_cenh3_intro.pdf)
- [ChIP-seq - how does the transcription factor ABF3 respond to abscisic acid?](./chip_seq_abf3.md) - local analysis: mapping, peaks, differential binding, motifs, RNA-seq
  - Introduction slides: [chipseq_abf3_intro.pdf](./slides/chipseq_abf3_intro.pdf)
  - Alternative: [the same analysis with a coding agent (opencode)](./chip_seq_abf3_agent.md) - plan the analysis, steer the agent, check and interpret the results
    - Introduction slides: [chipseq_abf3_agent_intro.pdf](./slides/chipseq_abf3_agent_intro.pdf)
- Optional: [Integrative Genomics Viewer](./Integrative_Genomics_Viewer.md) 
- Getting help from chatbots and coding agents: [ai_help_intro.pdf](./slides/ai_help_intro.pdf)

# Week 9 (Nov 23)

## Creating phylogenetic tree
  - Introduction and solutions: [phylogeny_intro.pdf](./slides/phylogeny_intro.pdf) - how to read a tree, the three cases, and the solutions (shown after the exercises)
  - [Exercise 1 - Comparison of phylogenetic trees based on amino acid and nucleotide sequences of ubiquitin gene](./ubiquitin_tree_example.md#comparison-of-phylogenetic-trees-based-on-amino-acid-and-nucleotide-sequences-of-ubiquitin-gene)
  - [Exercise 2 - The case of the Florida dentist](./florida_case_dentist.md#the-case-of-the-florida-dentist)
  - [Exercies 3 - Origin of HIV](./origin_of_hiv.md)

# Week 10 (Nov 30)

## Structural bioinformatics
  - Introduction and solutions: [structure_intro.pdf](./slides/structure_intro.pdf) - how to read a structure, what pLDDT and PAE mean, and the solutions
  - [Exercise 10.1 - From a sequence to a structure](./pdb_database.md#exercise-101---from-a-sequence-to-a-structure) - UniProt, PDB, AlphaFold DB, validation metrics, AlphaMissense
  - [Exercise 10.2 - Looking at haemoglobin](./molstar.md#exercise-102---looking-at-haemoglobin) - Mol* viewer: components, colouring, superposition, figure export
  - [Exercise 10.3 - Fold a protein, then test the model](./structure_prediction.md#exercise-103---fold-a-protein-then-test-the-model) - ESMFold from the terminal, comparison with AlphaFold and with the crystal structure, structure search with Foldseek

### Homework
  - [Exercise 10.4 - Where would you aim an antibody?](./epitope_selection_exercise.md#exercise-104---where-would-you-aim-an-antibody) - assessed: epitope selection on the Nipah virus glycoprotein
  - [Exercise 10.5 - A GPCR and its partner, step by step](./AlphaFold3_example.md#exercise-105---a-gpcr-and-its-partner-step-by-step) - optional bonus: AlphaFold 3 complexes, ligands and phosphorylation

# Week 11
- Credit test