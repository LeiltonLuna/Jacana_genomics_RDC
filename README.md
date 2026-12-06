# Jacana_genomics_RDC
Population genomics code repository for my research on "genomic signal of character displacement in a bird hybrid zone".

This repository accompanies a study investigating the evolutionary processes underlying plumage color divergence between the Northern Jacana (*Jacana spinosa*) and the Wattled Jacana (*Jacana jacana*). The analytical workflow integrates plumage reflectance measurements, bioclimatic data, whole-genome sequencing, population genomics, demographic modeling, and inference of historical allele frequency trajectories to evaluate the timing of plumage divergence relative to secondary contact.

## Study system and datasets

- **Plumage coloration:** dorsal plumage reflectance from 132 adult museum specimens of both sexes, sampled across allopatric and parapatric populations. Three replicate measurements per individual were obtained from the mantle over the 300–700 nm spectral range.
- **Whole-genome sequencing:** 27 individuals representing three taxa, including samples from the contact zone in western Panama and allopatric populations in Costa Rica and eastern Panama.

| Taxon | Sample size |
| --- | ---: |
| *Jacana spinosa* | 10 |
| *Jacana jacana hypomelanea* (black morph) | 10 |
| *Jacana jacana jacana* (brown morph) | 7 |
| **Total** | **27** |

Sequencing was performed on an Illumina NovaSeq X Plus platform using 150-bp paired-end reads, with coverage ranging from 12× to 24×.

## Analytical workflow

### 1. Plumage color quantification

Reflectance spectra were processed in R using `pavo`. Three replicate measurements were averaged per individual, and two color metrics were calculated:

- **Brightness:** mean relative reflectance across 300–700 nm.
- **Redness:** slope of the linear regression of percent reflectance against wavelength.

### 2. Bioclimatic effects on plumage coloration

Annual mean temperature and annual precipitation were extracted from WorldClim at a spatial resolution of 2.5 arc-minutes using `geodata`. Bayesian multivariate models were fitted using `brms` to assess the effects of latitude, longitude, temperature, precipitation, and the temperature × precipitation interaction on brightness and redness, accounting for residual correlations between the two response variables.

Model settings:

- Variables standardized to mean zero and standard deviation one.
- Weakly informative normal priors, N(0, 1), for population-level effects.
- Four MCMC chains, 10,000 iterations per chain, including 5,000 warm-up iterations.
- Thinning interval of one.
- Model assessment using posterior predictive checks, leave-one-out cross-validation, trace plots, and autocorrelation plots.
- Effects evaluated using 95% credible intervals; p-values obtained using `bayestestR`.

### 3. Whole-genome processing and variant calling

The genomic workflow consists of the following steps:

1. Raw read quality assessment using `FastQC`.
2. Read filtering using `AdapterRemoval`.
3. Alignment to the *J. spinosa* reference genome using `Bowtie2`.
4. Alignment sorting and indexing using `SAMtools` and duplicate marking using `Picard`.
5. SNP calling using `BCFtools`.
6. Variant filtering using `VCFtools`.

Variant filtering thresholds:

| Parameter | Threshold |
| --- | ---: |
| Minimum read depth | 10 |
| Maximum read depth | 30 |
| Maximum missing data | 20% |
| Minimum minor allele frequency | 0.05 |

### 4. Population structure and admixture

Population structure was characterized using principal component analysis (PCA) implemented in `adegenet`. Individual ancestry proportions were estimated using the sparse non-negative matrix factorization (sNMF) algorithm in `LEA`.

Ancestral population numbers from K = 1 to K = 5 were evaluated, and the optimal K was selected based on the minimum cross-validation error.

### 5. Genome scans and signatures of selection

Genome-wide summary statistics were estimated in non-overlapping 50-kb windows using `pixy`:

- Weir and Cockerham's fixation index (F<sub>ST</sub>).
- Absolute genetic divergence (D<sub>XY</sub>).
- Nucleotide diversity (π).
- Tajima's D.

Lineage-specific differentiation was assessed using the Population Branch Statistic (PBS), calculated from pairwise F<sub>ST</sub> estimates among the three taxa. Nucleotide diversity and Tajima's D were examined across highly divergent genomic regions for patterns consistent with selective sweeps or balancing selection.

Cross-population extended haplotype homozygosity (XP-EHH) was estimated using `rehh`. Variants within 50-kb windows were phased using `WhatsHap`, and alleles were polarized using the *J. spinosa* reference genome. Regions with −log₁₀(p) ≥ 5 (p ≤ 10⁻⁵) were considered candidates for positive selection. SNPs with strong XP-EHH signals were used to characterize local haplotype structure.

### 6. Demographic inference

Alternative scenarios of divergence and gene flow between *J. spinosa* and *J. jacana* were evaluated using `fastsimcoal2`. The joint site frequency spectrum (jSFS) was generated using `dadi`.

Three demographic models were compared:

1. Strict isolation.
2. Continuous gene flow.
3. Isolation followed by secondary contact.

| Parameter | Setting |
| --- | --- |
| Independent replicates per model | 50 |
| Expectation–conditional maximization cycles | 40 |
| Simulations | 100,000 |
| Model comparison | AIC and relative AIC weights |
| Parametric bootstrap replicates | 50 |
| Mutation rate | 8.11 × 10⁻⁹ substitutions per site per generation |

The run with the highest composite likelihood was retained for each model. Parameter confidence intervals for the best-fitting model were estimated using parametric bootstrapping.

### 7. Derived allele frequency trajectories

Historical allele frequency trajectories and selection coefficients were inferred using `CLUES` for candidate SNPs showing lineage-specific signatures of selection in the black morph of *J. jacana*.

Candidate SNPs were identified from overlapping PBS outliers and XP-EHH signals. Variants were phased using `WhatsHap` and polarized using the *J. spinosa* reference genome, retaining sites with unambiguous ancestral states. Local genealogies were inferred using `Relate` from phased variants within 50-kb flanking regions around each focal SNP.

The Wright–Fisher model was parameterized as follows:

| Parameter | Setting |
| --- | --- |
| Effective population size (N<sub>e</sub>) | 6,145 |
| Mutation rate | 8.11 × 10⁻⁹ substitutions per site per generation |
| Likelihood-ratio threshold for selection | ≥ 5 |
| Trajectory uncertainty | 95% credible intervals |

Effective population size was obtained from the best-fitting demographic model. Posterior mean allele frequency trajectories were evaluated relative to the timing of secondary contact to distinguish selection during divergence from selection associated with secondary contact.

## Software and dependencies

The following software versions were reported in the study methods.

| Software / R package | Version | Application |
| --- | --- | --- |
| pavo | 2.10.0 | Reflectance processing |
| geodata | 0.6.9 | Bioclimatic data extraction |
| brms | 2.23.0 | Bayesian multivariate models |
| bayestestR | 0.20.0 | Bayesian inference summaries |
| FastQC | 0.12.0 | Read quality assessment |
| AdapterRemoval | 2.3.4 | Read filtering |
| Bowtie2 | 2.5.1 | Read alignment |
| SAMtools | 1.21 | Alignment processing |
| Picard | 2.18.2 | Duplicate marking |
| BCFtools | 1.21.1 | Variant calling |
| VCFtools | 0.1.17 | Variant filtering |
| adegenet | 2.11.1 | Principal component analysis |
| LEA | 3.23.0 | Admixture inference |
| pixy | 2.0.0 | Window-based population genomic statistics |
| rehh | 3.2.2 | XP-EHH analysis |
| WhatsHap | 2.8 | Variant phasing |
| fastsimcoal2 | 2.5.2 | Demographic inference |
| dadi | 1.7 | Site frequency spectrum generation |
| Relate | 1.2.2 | Local genealogy inference |
| CLUES | v0 | Allele frequency trajectories and selection inference |

## Data availability

### Reference genome

- Species: *Jacana spinosa*
- Assembly: `bJacSpi.2cell`
- GenBank accession: [GCA_055821285.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_055821285.1/)
- Reference genome BioProject: [PRJNA1310193](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1310193)

### Environmental data

Bioclimatic variables were obtained from [WorldClim](https://www.worldclim.org/).

### Sample metadata and study data

Specimen and sequencing metadata are described in the accompanying manuscript's Supplemental Information (Document S2). The reference genome accession above identifies the assembly used for mapping, not the raw sequencing reads generated for this study.

## Reproducibility

To reproduce the analyses, use the software versions and parameters listed above, prepare the corresponding input datasets, and adjust file paths and computing-environment settings in the analysis scripts. Genome processing must precede analyses based on filtered variants. Demographic inference and genome scans provide the inputs for historical allele frequency inference.

## Citation

If you use these scripts or analytical workflows, please cite the associated manuscript.
