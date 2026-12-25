# Guest Series – Introduction to Bioinformatics

The presentations are designed for students with a biology background and no prior programming or statistics experience.
One gene, **HBB** (β-globin, the gene behind sickle cell disease), runs through the presentations as a common example:
from its sequence and structure, to the sickle-cell variant rs334 in a VCF file, to a genome-wide association study
of severe malaria.

---

## Presentations overview

| Day | Lecture | Topics | Materials |
|-----|---------|--------|-----------|
| 1 | **Introduction to Bioinformatics** | What bioinformatics is; sequencing data (A, T, G, C), how it is generated and stored; public resources and databases; the computational toolkit | [Slides](Day_01/Lecture%2001.pptx)  |
| 2 | **Sequences, Genes and Variants** | DNA strands and the reverse complement; exons, introns, ORFs and translation; the FASTA format; sequence alignment and BLAST; variants and the VCF format; the 1000 Genomes Project | [Slides](Day_02/Lecture%2002.pptx)  |
| 3 | **p-values and Multiple Testing** | Null hypotheses; one- and two-sided p-values; false positives and false negatives; multiple testing; Bonferroni and Benjamini–Hochberg (FDR); introduction to R and RStudio | [Slides](Day_03/Lecture%2003.pptx)  |
| 4 | **Genome-Wide Association Studies** | What a GWAS is and what it is used for; the five inputs (genotype, phenotype, map, kinship, covariates); GLM, MLM and FarmCPU; genome-wide significance and FDR; Manhattan and regional plots | [Slides](Day_04/Lecture%2004.pptx)  · [Exercise](#hands-on-exercise-a-gwas-of-severe-malaria-day-4) |
| 5 | **AI in Biology and Bioinformatics** | AI, machine learning and large language models; general AI assistants; specialised biological AI (e.g. Biomni, AlphaFold); AI agents and retrieval-augmented generation; hallucinations, bias and responsible use | [Slides](Day_05/Lecture_05.pptx) |

Each outline (Word and PDF) gives students a short, readable overview of the lecture: learning objectives, what to
expect, key takeaways, key terms and further reading.

---

## Repository structure

```
.
├── Day_01/                          Introduction to Bioinformatics
│   ├── Lecture 01.pptx
│   ├── 3WTG.pdb                     Crystal structure of emu haemoglobin (Protein Data Bank)
│   └── HBB_Protein/                 HBB protein and mRNA sequences downloaded with NCBI Datasets
│
├── Day_02/                          Sequences, Genes and Variants
│   ├── Lecture 02.pptx
│   ├── data/
│   │   ├── test.vcf                 Subset of the 1000 Genomes Project Phase 3 VCF (GRCh37)
│   │   ├── test_small.vcf           Smaller subset for quick exploration
│   │   └── VCFv4.2.pdf              The VCF v4.2 file format specification
│   └── Assignments/                 Student presentations
│
├── Day_03/                          p-values and Multiple Testing
│   ├── Lecture 03.pptx
│   └── Assignment/                  Assignment: download and work with the HBB sequence from NCBI
│
├── Day_04/                          Genome-Wide Association Studies
│   ├── Lecture 04.pptx
│   ├── excercise/                   Hands-on GWAS (simulated data + R script)
│   └── results/                     Example output from the exercise
│
└── Day_05/                          AI in Biology and Bioinformatics
    └── Lecture_05.pptx
```

---

## Software and resources used

- **R** and **RStudio** for statistics and the GWAS exercise; the **rMVP** package for GWAS
- **WSL** (Windows Subsystem for Linux), set up by students as an assignment for the command-line sessions
- **NCBI** (Gene, Datasets, BLAST, ORFfinder): [ncbi.nlm.nih.gov](https://www.ncbi.nlm.nih.gov/)
- **UCSC Genome Browser**: [genome.ucsc.edu](https://genome.ucsc.edu/)
- **Ensembl**: [ensembl.org](https://www.ensembl.org/) · **UniProt**: [uniprot.org](https://www.uniprot.org/)
- **Protein Data Bank**: [rcsb.org](https://www.rcsb.org/)
- **1000 Genomes Project / IGSR**: [internationalgenome.org](https://www.internationalgenome.org/)
- **GWAS Catalog**: [ebi.ac.uk/gwas](https://www.ebi.ac.uk/gwas/)

---

## Data sources

| Data | Source |
|------|--------|
| HBB protein and mRNA (`Day_01/HBB_Protein/`) | [NCBI Datasets](https://www.ncbi.nlm.nih.gov/datasets/) |
| Emu haemoglobin structure (`Day_01/3WTG.pdb`) | [Protein Data Bank, entry 3WTG](https://www.rcsb.org/structure/3WTG) |
| 1000 Genomes VCF subsets (`Day_02/data/`) | [1000 Genomes Project Phase 3](https://www.internationalgenome.org/) |
| VCF specification (`Day_02/data/VCFv4.2.pdf`) | [samtools/hts-specs](https://samtools.github.io/hts-specs/) |
| GWAS dataset (`Day_04/excercise/`) | Simulated for this course |

Please see each original source for its terms of use.

---
## LICENSE

MIT License

Copyright (c) 2026 Deshan Perera

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.

