# Perturbseq GI Analysis Approach - Executive Summary

**Report Date:** 2025-11-08
**Approach:** Norman et al. (Science 2019) - Genetic Interaction Manifolds
**Repository:** Perturbseq_GI (thomasmaxwellnorman/Perturbseq_GI)
**Field:** Single-Cell Perturb-seq Analysis for Genetic Interactions

---

## Overview

The Norman et al. 2019 approach represents a **manifold-based framework** for analyzing genetic interactions (GIs) using high-dimensional single-cell transcriptional phenotypes from Perturb-seq experiments. This method moves beyond scalar fitness measurements to characterize interactions using the full transcriptional state space.

### Key Innovation

**From Fitness to Phenotypic Manifolds:** Traditional genetic interaction screens measure binary outcomes (growth/death) or scalar fitness. This approach leverages single-cell RNA-seq to capture ~20,000-dimensional phenotypes per perturbation, constructing a "GI manifold" that reveals functionally distinct outcomes masked by scalar measurements.

---

## Experimental System

### Cell Model
- **Cell Line:** K562 (human chronic myelogenous leukemia)
- **Rationale:** Multilineage hematopoietic differentiation capacity
- **System:** SunTag CRISPRa for gain-of-function perturbations
- **Genes:** 112 "hit" genes from growth-based screen

### Data Scale
- **Fitness Screen:** 28,680 unique sgRNA pairs
- **Perturb-seq Profiling:** 287 conditions (132 pairs + singles)
- **Cells Profiled:** ~110,000 single cells
- **Median Coverage:** 273 cells per condition

---

## Core Analytical Pipeline

### 1. Data Processing
- **Normalization:** Gem-group-specific control normalization
  - Each sequencing lane normalized to its control distribution
  - Accounts for batch effects
  - Expression values as Z-scores relative to controls

### 2. Dimensionality Reduction
- **Method:** UMAP (Uniform Manifold Approximation and Projection)
- **Input:** Mean expression profiles (287 conditions)
- **Output:** 2D manifold visualization
- **Clustering:** HDBSCAN for stable perturbation groups

### 3. Interaction Quantification
- **Linear Model:** δ_ab = c₁δ_a + c₂δ_b + ε
  - δ_ab: Double perturbation effect
  - δ_a, δ_b: Single perturbation effects
  - c₁, c₂: Coefficients (deviation from additivity)
  - ε: Residual
- **Performance:** R² = 0.71 (explains 71% of variance)

### 4. Interaction Classification
Based on coefficient values and residual distance:
- **Epistasis:** Asymmetric coefficients (one masks the other)
- **Suppression:** Both coefficients < 1 (mutual attenuation)
- **Synergy:** Coefficients > 1 (amplification)
- **Neomorphic:** High residual (novel phenotype)

### 5. Prediction
- **Method:** Matrix factorization with transcriptional similarity constraints
- **Input:** 10% measured interactions + side information
- **Output:** Predicted GI scores for unobserved pairs
- **Accuracy:** Spearman ρ ≈ 0.5

---

## Major Findings

### Biological Discoveries

1. **Distinct Phenotypic Outcomes**
   - Cell cycle arrest cluster
   - Erythroid differentiation cluster
   - Granulocytic differentiation cluster
   - Megakaryocytic priming cluster
   - **Insight:** Equivalent fitness measurements hide diverse cellular states

2. **CBL-CNN1 Synergy**
   - 6-39× induction of hemoglobin genes
   - 13× induction of iron importer SLC25A37
   - 2× induction of CD235a (erythroid marker)
   - Validated in HUDEP2 erythroid progenitor cells
   - **Insight:** Unexpected differentiation synergy

3. **Pathway Ordering**
   - DUSP9 (phosphatase) → MAPK1 (kinase) → ETS2 (TF)
   - Inferred from asymmetric coefficient patterns
   - **Insight:** Linear regulatory pathway reconstructed

4. **Single-Cell Heterogeneity**
   - Cell-to-cell variability in response
   - Distinct gene sensitivity classes
   - Antagonistic dynamics within populations
   - **Insight:** Stochastic or historical effects

### Methodological Advances

1. **Transcriptional Side Information**
   - 10% sampling + manifold structure predicts 90% of interactions
   - Enables scaling to entire proteome (~20,000 genes)
   - **Efficiency:** ~10⁶ cells for full protein-coding genome

2. **Minimal Cell Requirements**
   - ~50 cells per perturbation sufficient
   - Down from 273 median in this study
   - **Scalability:** 100× reduction possible

---

## Technical Specifications

### Library (perturbseq Python Package)

**Components:**
- 44 total functions/classes
- 27 public API exports
- 2,547 lines of code

**Key Modules:**
- `CellPopulation`: Core data structure
- `normalize_to_gemgroup_control()`: Batch normalization
- `ks_de()`: Kolmogorov-Smirnov differential expression
- `add_cell_cycle_scores()`: Cell cycle regression
- `PCAUMAPReducer`: Dimensionality reduction
- `tree_selector()`: Random forest feature selection

**Dependencies:**
- pandas, numpy, scipy (data handling)
- scikit-learn (machine learning)
- umap-learn (manifold learning)
- statsmodels (statistical testing)

---

## Strengths

### Biological

1. **Rich Phenotypic Information**
   - Captures ~20,000 features per cell
   - Reveals mechanisms invisible to fitness screens
   - Enables discovery of unexpected interactions (CBL-CNN1)

2. **Functionally Meaningful Classification**
   - Distinguishes suppressors from epistasis
   - Identifies neomorphic interactions
   - Quantifies interaction strength continuously

3. **Pathway Inference**
   - Asymmetric coefficients reveal regulatory order
   - Single-cell resolution shows population dynamics
   - Mechanistic insights from expression patterns

### Computational

4. **Scalable Prediction Framework**
   - Matrix factorization enables genome-scale prediction
   - Transcriptional similarity as informative prior
   - Validated downsampling shows efficiency gains

5. **Robust Statistical Methods**
   - Batch correction (gem-group normalization)
   - Multiple testing correction (FDR)
   - Cell cycle regression removes confounders

6. **Comprehensive Software**
   - Well-documented Python library
   - Reproducible workflows
   - Modular design for extension

---

## Weaknesses

### Biological

1. **Cell Line Dependency**
   - K562 is tumor-derived (abnormal karyotype)
   - Limited to hematopoietic differentiation
   - Results may not generalize to other contexts
   - **Impact:** Unknown if findings apply to primary cells

2. **Gain-of-Function Bias**
   - CRISPRa overexpression is non-physiological
   - Stoichiometry effects may confound interactions
   - Loss-of-function (CRISPRi/KO) may differ
   - **Impact:** Complements but doesn't replace LOF screens

3. **Growth-Based Preselection**
   - Initial 112 genes chosen for fitness effects
   - Misses interactions without growth phenotypes
   - Biased toward cell cycle/differentiation
   - **Impact:** Limited scope of discoverable interactions

### Computational

4. **Linear Model Limitations**
   - R² = 0.71 means 29% unexplained variance
   - Assumes additive baseline (may not hold universally)
   - Higher-order interactions not captured
   - **Impact:** Complex interactions may be misclassified

5. **UMAP Interpretation Challenges**
   - Non-linear projection can distort distances
   - Hyperparameter sensitivity (n_neighbors, metric)
   - 2D visualization loses information
   - **Impact:** Manifold structure may be artifacts

6. **Prediction Accuracy**
   - Spearman ρ ≈ 0.5 is moderate correlation
   - Requires 10% experimental coverage (still thousands of pairs)
   - Performance on rare/weak interactions unknown
   - **Impact:** Cannot fully replace experimental measurement

### Technical

7. **Experimental Complexity**
   - Requires specialized sgRNA libraries
   - Demultiplexing requires unique guide assignments
   - Higher technical failure rate than bulk RNA-seq
   - **Impact:** Not accessible to all labs

8. **Computational Requirements**
   - Large-scale single-cell data (~10GB per experiment)
   - UMAP and clustering computationally intensive
   - Requires bioinformatics expertise
   - **Impact:** Barrier to adoption

9. **Cell Number Requirements**
   - Even with downsampling, needs ~50 cells/condition
   - 287 conditions × 50 cells = 14,350 cells minimum
   - Genome-scale would be ~1-2 million cells
   - **Impact:** Cost and throughput limitations

---

## Comparison to Alternative Approaches

### vs. Traditional Fitness Screens (e.g., SGA, E-MAP)

**Advantages:**
- Reveals mechanistic details (not just growth)
- Distinguishes functionally distinct phenotypes
- Single-cell resolution shows heterogeneity

**Disadvantages:**
- More expensive (scRNA-seq vs sequencing barcodes)
- Lower throughput (thousands vs millions of pairs)
- Requires computational expertise

### vs. Image-Based Perturb-seq (e.g., Perturb-Seq + Imaging)

**Advantages:**
- Deeper molecular phenotyping (~20K features vs ~100 image features)
- Directly measures transcriptional responses
- Captures cell state transitions

**Disadvantages:**
- No spatial information
- Cannot measure morphology, localization, dynamics
- Lower throughput than imaging

### vs. Pooled Optical Screens (e.g., sci-Plex + Imaging)

**Advantages:**
- Simpler demultiplexing (guide sequencing)
- Established analytical pipelines
- Well-suited for transcriptional phenotypes

**Disadvantages:**
- Cannot combine with microscopy
- No real-time observation
- Limited to endpoint measurements

### vs. Bulk RNA-Seq Perturbation Screens

**Advantages:**
- Single-cell resolution reveals heterogeneity
- Identifies subpopulations with distinct responses
- Enables trajectory analysis

**Disadvantages:**
- Higher cost per condition
- More complex library construction
- Sparser data (dropout)

---

## Ideal Use Cases

### Where This Approach Excels

1. **Discovery-Oriented GI Screens**
   - When mechanisms are unknown
   - When fitness doesn't capture phenotype
   - When population heterogeneity matters

2. **Pathway Characterization**
   - Ordering regulators in pathways
   - Identifying feedback loops
   - Characterizing regulatory logic

3. **Differentiation/Cell State Studies**
   - Tracking state transitions
   - Identifying differentiation drivers
   - Understanding lineage decisions

4. **Synergy Discovery**
   - Finding unexpected interactions
   - Predicting unobserved combinations
   - Prioritizing experimental follow-up

### Where Alternative Approaches May Be Better

1. **Large-Scale Screens (>10K pairs)**
   - Fitness-based approaches more practical
   - Cost scales unfavorably with scRNA-seq

2. **Spatial/Temporal Dynamics**
   - Imaging-based approaches capture these
   - Single-cell RNA-seq is snapshot only

3. **Protein-Level Phenotypes**
   - Flow cytometry more cost-effective
   - Direct protein measurement

4. **Essential Gene Interactions**
   - Loss-of-function may be more informative
   - CRISPRa limited to activatable genes

---

## Field Context

### Position in Perturb-Seq Landscape

**Timeline:**
- 2016: Perturb-seq introduced (Dixit et al., Adamson et al.)
- 2019: This work (Norman et al.) - first large-scale GI map
- 2020+: Variants (CROP-seq, Mosaic-seq, etc.)

**Distinguishing Features:**
- Focus on genetic interactions (most prior work: single perturbations)
- Integration of fitness and transcriptional screens
- Prediction framework using manifold structure

**Influence:**
- Established GI manifolds as analytical framework
- Demonstrated prediction feasibility
- Motivated follow-up screens (Replogle et al. 2022)

---

## Future Directions

### Identified by Authors

1. **Genome-Scale Coverage**
   - 10⁶ cells to profile all protein-coding genes
   - Hybrid experimental-computational approach
   - Focus measurements on informative pairs

2. **Cancer Synthetic Lethality**
   - Apply to tumor-specific vulnerabilities
   - Predict drug combinations
   - Personalized interaction maps

3. **Disease Mechanisms**
   - Genetic modifiers of disease genes
   - Therapeutic target identification
   - Pathway dysregulation in disease

### Broader Opportunities

4. **Multi-Modal Integration**
   - Combine with ATAC-seq (chromatin)
   - Combine with protein measurements (CITE-seq)
   - Combine with spatial transcriptomics

5. **Temporal Dynamics**
   - Time-course Perturb-seq
   - Capture state transitions
   - Model regulatory kinetics

6. **Cross-Context Validation**
   - Test in primary cells
   - Test across cell types
   - Test in vivo (challenging)

---

## Key Metrics Summary

| Metric | Value | Context |
|--------|-------|---------|
| Cells profiled | 110,000 | ~275 per condition |
| Conditions | 287 | 132 pairs + singles |
| Genes targeted | 112 | From fitness screen |
| Model R² | 0.71 | Linear GI model |
| Prediction ρ | 0.5 | From 10% sampling |
| Required cells | 50 | Per condition (validated) |
| DE test | KS (α=0.001) | Kolmogorov-Smirnov |
| Normalization | Gem-group control | Batch correction |
| DR method | UMAP | Manifold learning |
| Clustering | HDBSCAN | Density-based |

---

## Conclusion

The Norman et al. 2019 approach represents a **paradigm shift from scalar to phenotypic genetic interaction analysis**. By leveraging single-cell transcriptional profiling, it reveals mechanistic insights and functionally distinct outcomes invisible to traditional fitness screens.

**Strengths:** Rich phenotyping, mechanistic insights, scalable prediction, robust software
**Weaknesses:** Cost, throughput, model limitations, cell line dependency
**Best For:** Discovery-oriented screens, pathway characterization, differentiation studies
**Less Ideal For:** Large-scale screens (>10K pairs), spatial dynamics, essential genes

This approach is highly complementary to existing methods and represents an important addition to the genetic interaction screening toolkit, particularly for contexts where phenotypic complexity is expected to be informative.

---

**Report Section:** 1 of 7
**Next:** 02_BIOLOGICAL_FOUNDATIONS.md
