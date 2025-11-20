# Comprehensive Strengths & Weaknesses Analysis
# Norman et al. Perturb-seq GI Approach

**Report Section:** 4 of 7
**Focus:** Critical evaluation for cross-method comparison

---

## Evaluation Framework

### Categories Evaluated
1. **Biological Insight** - Depth of mechanistic understanding
2. **Statistical Rigor** - Validity and robustness of methods
3. **Computational Efficiency** - Speed, scalability, resource requirements
4. **Experimental Feasibility** - Ease of implementation, accessibility
5. **Data Quality** - Resolution, coverage, noise characteristics
6. **Generalizability** - Applicability across contexts
7. **Cost-Benefit** - Return on investment (insights per dollar/effort)

---

## STRENGTHS

### 1. Biological Insight (★★★★★ 5/5)

#### Rich Phenotypic Information
**Strength:** ~20,000 features per cell vs single fitness measurement

**Evidence:**
- Identifies functionally distinct outcomes with equal fitness (erythroid vs granulocytic both reduce growth)
- Reveals unexpected synergies (CBL-CNN1 → erythroid differentiation)
- Captures cell state transitions (not just binary alive/dead)

**Impact:** Enables mechanistic discovery impossible with scalar phenotypes

**Comparison to Field:**
- Traditional fitness screens: 1 feature (★☆☆☆☆)
- Image-based: ~100 features (★★★☆☆)
- Bulk RNA-seq: ~20K features but population average (★★★★☆)
- **This approach:** ~20K features × single-cell resolution (**★★★★★**)

#### Pathway Reconstruction
**Strength:** Infers regulatory order from asymmetric coefficients

**Evidence:**
- DUSP9 → MAPK1 → ETS2 pathway reconstructed
- Epistasis patterns reveal upstream/downstream relationships
- Matches known biochemistry (validates approach)

**Impact:** De novo pathway discovery without prior knowledge

**Limitations:**
- Requires strong asymmetry (subtle epistasis may be missed)
- Linear pathways easier than networks
- Directionality requires interpretation

#### Single-Cell Heterogeneity
**Strength:** Reveals population structure and dynamics

**Evidence:**
- DUSP9/MAPK1 cells show antagonistic gene classes along principal curve
- Identifies subpopulations with distinct responses
- Captures cell-to-cell variability (biological not just technical)

**Impact:** Population-level measurements miss biological complexity

**Comparison to Field:**
- Bulk methods: Population average (★★☆☆☆)
- **Single-cell methods:** Heterogeneity captured (**★★★★★**)

### 2. Statistical Rigor (★★★★☆ 4/5)

#### Robust Differential Expression
**Strength:** Non-parametric KS test, conservative FDR correction

**Evidence:**
- KS test makes no distributional assumptions
- Benjamini-Yekutieli FDR controls false positives under dependence
- α = 0.001 very stringent (low false positive rate)

**Impact:** High confidence in DE gene calls

**Validation:**
- Identifies known marker genes (GATA1 → erythroid, etc.)
- Consistent with literature

#### Batch Correction
**Strength:** Gem-group normalization removes lane effects

**Evidence:**
- Each lane normalized to its own control distribution
- 8 lanes in study would show batch effects without correction
- Z-scores across lanes comparable

**Impact:** Essential for multi-lane experiments, validated improvement in clustering

#### Model Interpretability
**Strength:** Linear GI model has clear biological interpretation

**Evidence:**
- Coefficients map to interaction types (epistasis, synergy, suppression)
- R² = 0.71 explains substantial variance
- Residuals identify neomorphic interactions

**Impact:** Quantitative, continuous classification vs binary categories

**Limitations:**
- Linear assumption may not hold (29% variance unexplained)
- No comparison to non-linear alternatives

### 3. Scalability & Prediction (★★★★☆ 4/5)

#### Prediction Framework Reduces Experimental Burden
**Strength:** 10% measurement predicts 90% with ρ = 0.5

**Evidence:**
- Matrix factorization with transcriptional similarity
- Downsampling validation shows robustness
- Structure preserved in predicted maps

**Impact:** Enables genome-scale screens (10× reduction in effort)

**Calculation:**
- Full pairwise screen: 20,000 genes → 200 million pairs
- 10% sampling: 20 million pairs
- At 50 cells/pair: 1 billion cells → ~$10-100M at current costs
- **Still expensive but feasible**

**Limitations:**
- ρ = 0.5 is moderate (not perfect prediction)
- Weak/rare interactions less accurate
- Requires 10% measurement (still large number)

#### Minimal Cell Requirements
**Strength:** ~50 cells per condition sufficient

**Evidence:**
- Downsampling analysis validates 50-cell threshold
- DE gene counts correlate ρ > 0.9 with full data
- Model R² stable at 50 cells

**Impact:** ~5× reduction from 273 median (original study)

**Genome-scale calculation:**
- 20,000 genes × 50 cells = 1 million cells
- At $0.10-1 per cell → $100K-1M for genome singles
- Pairs: 20M × 10% × 50 = 100 million cells → $10-100M

### 4. Software & Reproducibility (★★★★★ 5/5)

#### Well-Documented Python Library
**Strength:** 2,547 lines of production code, 27 public functions

**Evidence:**
- Complete documentation (our audit: 100% coverage)
- Modular design (CellPopulation class, normalize functions, DE tests)
- Notebook workflows reproduce all figures

**Impact:** Accessible to researchers, extensible for new analyses

**Comparison:**
- Many Perturb-seq methods lack software (★☆☆☆☆)
- Some have undocumented code (★★☆☆☆)
- **This:** Comprehensive library (**★★★★★**)

#### Reproducible Workflows
**Strength:** Jupyter notebooks reproduce all analyses

**Evidence:**
- GI_generate_populations.ipynb (data processing)
- GI_dimensionality_reduction.ipynb (UMAP)
- GI_optimal_umap.ipynb (parameter tuning)
- 12 total notebooks covering all figures

**Impact:** Researchers can reproduce/adapt analyses

---

## WEAKNESSES

### 1. Biological Generalizability (★★☆☆☆ 2/5)

#### Cell Line Dependency - CRITICAL
**Weakness:** K562 is cancer cell line with abnormal karyotype

**Evidence:**
- Near-triploid (66 chromosomes, normal = 46)
- BCR-ABL fusion (CML-specific oncogene)
- Adapted to culture (decades of passaging)

**Impact:** GIs may be K562-specific, not generalizable

**Comparison to Primary Cells:**
- Unknown which GIs replicate in primary hematopoietic cells
- CBL-CNN1 validated in HUDEP2 (also immortalized line)
- No validation in patient-derived cells or in vivo

**Severity:** HIGH - fundamental question about applicability

#### Context Specificity
**Weakness:** Hematopoietic system, gain-of-function only

**Evidence:**
- 112 genes selected for growth effects in K562
- CRISPRa limited to activatable genes
- Differentiation phenotypes specific to blood lineages

**Impact:** Cannot generalize to:
- Other tissue types (neurons, epithelial, etc.)
- Loss-of-function interactions (CRISPRi/KO different)
- Non-growth phenotypes (immune response, metabolism)

**Example:**
- MAPK pathway: ubiquitous, but K562 effects may differ from neurons
- Erythroid differentiation: blood-specific, not relevant to brain

**Mitigation:**
- Authors acknowledge limitation
- Recommend testing in multiple contexts
- **Not yet done** for most GIs

### 2. Experimental Complexity (★★☆☆☆ 2/5)

#### Technical Barriers - CRITICAL
**Weakness:** Requires specialized libraries, equipment, expertise

**Evidence:**
- Dual sgRNA library construction (non-trivial cloning)
- 10X Chromium platform ($100K+ instrument, $1K+ per run)
- Bioinformatics pipeline (UMAP, clustering, modeling)

**Impact:** Not accessible to most labs

**Comparison:**
- Fitness screens: Minimal equipment (incubator, sequencer)
- Flow cytometry: Widely available ($50K instrument)
- **Perturb-seq:** Specialized, expensive ($100K+ upfront, $10K+ per experiment)

**Adoption Barrier:**
- Limits who can perform these screens
- Slows field progress

#### Guide Demultiplexing Challenges
**Weakness:** Requires confident sgRNA assignment per cell

**Evidence:**
- "Good coverage" filter applied
- Cells with ambiguous guides excluded
- Multiplets (>1 cell per droplet) removed

**Impact:**
- Loss of cells (reduced effective throughput)
- Potential bias (only confident assignments kept)
- Doublet perturbations confused with true double perturbations

**Failure Modes:**
- Low guide RNA capture (technical dropout)
- Guide misassignment (wrong perturbation)
- Multiplet detection imperfect (false double GIs)

### 3. Throughput & Cost (★★★☆☆ 3/5)

#### Lower Throughput Than Fitness Screens
**Weakness:** 287 conditions vs millions in fitness screens

**Evidence:**
- Norman et al.: 132 pairs (vs 28,680 tested in fitness screen)
- **196× fewer** pairs tested with Perturb-seq
- Fitness screen throughput: millions of pairs

**Impact:** Cannot achieve comprehensive coverage

**Cost Comparison (order of magnitude):**
- Fitness screen (SGA, E-MAP): $10K-100K for genome-wide
- Perturb-seq: $10M-100M for genome-wide (with 10% sampling)
- **100-1000× more expensive**

**Trade-off:**
- Fitness screens: high throughput, low information content
- Perturb-seq: low throughput, high information content
- **Use case matters**

#### Cost per Cell
**Weakness:** scRNA-seq is expensive

**Current Costs (2024):**
- 10X Chromium: ~$0.50-1 per cell (reagents only)
- Sequencing: ~$0.10-0.50 per cell (moderate depth)
- **Total:** ~$0.60-1.50 per cell

**Genome-Scale Calculation:**
- 1M cells (singles): $600K-1.5M
- 100M cells (10% of pairs): $60M-150M
- **Prohibitively expensive**

**Trend:**
- Costs decreasing (10× drop over 10 years)
- But still expensive for large screens

### 4. Computational Limitations (★★★☆☆ 3/5)

#### Linear Model Explains Only 71% Variance
**Weakness:** 29% of phenotypic variance unexplained

**Evidence:**
- Mean R² = 0.71 across 132 pairs
- Range: some pairs R² < 0.5 (poorly fit)
- No systematic testing of non-linear models

**Impact:**
- Complex interactions misclassified
- Neomorphic interactions lumped with "unexplained"
- May miss biologically important non-linearities

**Alternatives Not Tested:**
- Polynomial models (quadratic, cubic)
- Interaction terms (δ_a × δ_b)
- Non-parametric models (kernel methods)

**Open Question:**
- Is linear model optimal?
- Would non-linear models improve R²?
- Trade-off: interpretability vs accuracy

#### UMAP Interpretability Challenges
**Weakness:** 2D projection distorts high-dimensional structure

**Evidence:**
- Non-linear transformation (distances not preserved exactly)
- Hyperparameter sensitivity (n_neighbors, metric affect results)
- Potential artifacts (false clusters, distorted relationships)

**Impact:**
- Cannot trust distances in 2D plot
- Cluster boundaries may be artifacts
- Requires validation with alternative methods

**Best Practices Not Always Followed:**
- Should test multiple hyperparameters
- Should validate clusters with differential expression
- Should compare to PCA, t-SNE, other DR methods

#### Prediction Accuracy Moderate
**Weakness:** Spearman ρ = 0.5 leaves much error

**Evidence:**
- ρ = 0.5 → 75% variance unexplained (since ρ² = 0.25)
- Individual predictions unreliable
- Weak/rare interactions poorly predicted

**Impact:**
- Cannot replace experimental measurement
- Requires validation of predicted GIs
- Useful for prioritization, not definitive answers

**Comparison:**
- Good prediction: ρ > 0.8 (64% variance explained)
- **This:** ρ = 0.5 (25% variance explained)
- Random: ρ = 0 (0% variance explained)

### 5. Data Quality & Statistical Power (★★★☆☆ 3/5)

#### Sparse scRNA-seq Data
**Weakness:** Dropout (stochastic zeros) reduces power

**Evidence:**
- Many genes have zero counts in individual cells
- Low UMI counts per cell (~2000-5000 typical)
- Gene detection limited by sequencing depth

**Impact:**
- Weak expression changes missed
- Statistical power reduced
- Requires larger cell numbers or deeper sequencing

**Trade-off:**
- Deeper sequencing: more UMIs per cell, but fewer cells per dollar
- More cells: better population coverage, but sparser per cell
- **Norman et al. chose more cells (273 median)**

#### Sample Size Per Condition
**Weakness:** 273 median cells (validation: 50 sufficient) still modest

**Evidence:**
- Bulk RNA-seq typically uses 3-6 replicates
- Single-cell "replicates" = cells, but pseudo-replication issues
- Cell-to-cell variability high

**Impact:**
- Weak GIs may not reach significance
- Rare subpopulations under-sampled
- Heterogeneity captured but statistical power for subgroups low

**Best Practices:**
- 50 cells: minimum for population average
- 273 cells: better for heterogeneity analysis
- **1000+ cells:** ideal for rare subpopulations

### 6. Endpoint Measurements (★★☆☆☆ 2/5)

#### No Temporal Dynamics - CRITICAL
**Weakness:** Snapshot after perturbation, misses kinetics

**Evidence:**
- Cells profiled at single time point
- Transient dynamics not captured
- Cannot distinguish early vs late effects

**Impact:**
- Misses temporal order of events
- Cannot infer causal chains from time
- Steady-state assumption may not hold

**Example:**
- A → B → C pathway: all genes affected at endpoint
- Cannot determine order without temporal data
- **Must infer from asymmetry (less certain)**

**Comparison:**
- Time-course Perturb-seq: possible but not done here
- **This:** Single endpoint (★★☆☆☆)

#### No Spatial Information
**Weakness:** Cannot measure localization, cell-cell interactions

**Evidence:**
- Dissociated cells (no tissue structure)
- Transcriptome only (no protein localization)
- Cannot measure secreted factors

**Impact:**
- Misses spatial regulation (e.g., morphogen gradients)
- Cannot study cell-cell communication
- Loses context of tissue microenvironment

**Comparison:**
- Spatial transcriptomics: captures location (but lower resolution)
- Imaging: measures localization, morphology
- **This:** No spatial info (★☆☆☆☆)

---

## COMPARATIVE STRENGTHS

### vs. Traditional Fitness Screens

| Feature | Fitness Screens | Perturb-seq GI | Winner |
|---------|----------------|----------------|--------|
| Throughput | Millions of pairs | Hundreds of pairs | Fitness |
| Cost | $10K-100K | $1M-100M | Fitness |
| Mechanistic insight | None (scalar) | Rich (~20K features) | **Perturb-seq** |
| Discovery potential | Low (fitness only) | High (unexpected synergies) | **Perturb-seq** |
| Accessibility | High (standard lab) | Low (specialized) | Fitness |

**Use Case:**
- Fitness screens: Large-scale discovery (which genes interact?)
- Perturb-seq: Deep characterization (how/why do they interact?)

### vs. Bulk RNA-Seq Perturbation Screens

| Feature | Bulk RNA-Seq | Perturb-seq GI | Winner |
|---------|--------------|----------------|--------|
| Features | ~20K (same) | ~20K (same) | Tie |
| Heterogeneity | Population average | Single-cell | **Perturb-seq** |
| Throughput | High (96-well plates) | Low (droplet limits) | Bulk |
| Cost per condition | $50-200 | $500-2000 | Bulk |
| Statistical power | Higher (less noise) | Lower (dropout) | Bulk |

**Use Case:**
- Bulk: High-throughput screens, population-level effects
- Perturb-seq: Heterogeneity matters, cell state transitions

### vs. Image-Based Perturb-Seq

| Feature | Imaging + Perturb | Transcriptional Perturb | Winner |
|---------|------------------|------------------------|--------|
| Modality | Morphology, localization | Gene expression | Context-dependent |
| Features | ~100 (image features) | ~20K (genes) | **Transcriptional** |
| Spatial info | Yes (cellular, subcellular) | No (dissociated) | **Imaging** |
| Throughput | High (microscopy fast) | Lower (scRNA-seq bottleneck) | Imaging |
| Analysis | Simpler (CNN, features) | Complex (DR, modeling) | Imaging |

**Use Case:**
- Imaging: Morphology, localization, spatial dynamics
- Transcriptional: Gene-level mechanisms, cell state

---

## CRITICAL ASSESSMENT

### What This Approach Does Best

1. **Mechanistic GI Discovery**
   - Best in class for discovering unexpected interactions with mechanisms
   - CBL-CNN1 example: would never be found by fitness alone
   - **Rating: ★★★★★**

2. **Pathway Reconstruction**
   - Asymmetric coefficients reveal pathway order
   - Single-cell heterogeneity shows dynamics
   - **Rating: ★★★★☆** (good but limited by linear model)

3. **Phenotypic Classification**
   - Distinguishes functionally different outcomes with same fitness
   - Continuous quantification (not just binary)
   - **Rating: ★★★★★**

### What This Approach Does Poorly

1. **Throughput**
   - Cannot compete with fitness screens for genome-scale coverage
   - Even with prediction, expensive
   - **Rating: ★★☆☆☆** (major limitation)

2. **Generalizability**
   - K562-specific, unclear which GIs replicate in other contexts
   - Requires validation in multiple systems
   - **Rating: ★★☆☆☆** (critical uncertainty)

3. **Spatial/Temporal Dynamics**
   - Endpoint measurement only
   - No spatial information
   - **Rating: ★☆☆☆☆** (not designed for this)

### Overall Assessment

**Strengths Summary:**
- Rich phenotypic information (★★★★★)
- Mechanistic discovery (★★★★★)
- Statistical rigor (★★★★☆)
- Software/reproducibility (★★★★★)
- Prediction framework (★★★★☆)

**Weaknesses Summary:**
- Generalizability (★★☆☆☆) - CRITICAL
- Experimental complexity (★★☆☆☆) - BARRIER
- Throughput/cost (★★★☆☆) - LIMITING
- Model limitations (★★★☆☆) - IMPROVABLE
- Endpoint measurements (★★☆☆☆) - BY DESIGN

**Overall Rating: ★★★★☆ (4/5)**

**Recommendation:**
- Excellent for discovery-oriented screens where mechanisms matter
- Not suitable for genome-scale screens (use fitness screens instead)
- Best used in focused follow-up after fitness screen identifies candidates
- Critical need: validation in multiple contexts to establish generalizability

---

**Report Section:** 4 of 7
**Next:** 05_COMPARISON_FRAMEWORK.md
