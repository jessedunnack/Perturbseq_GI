# Mathematical and Statistical Methods - Norman et al. Perturb-seq GI Approach

**Report Section:** 3 of 7
**Focus:** Quantitative methods, statistical tests, mathematical models

---

## Table of Contents

1. [Normalization Methods](#normalization-methods)
2. [Differential Expression Testing](#differential-expression-testing)
3. [Cell Cycle Regression](#cell-cycle-regression)
4. [Dimensionality Reduction](#dimensionality-reduction)
5. [Linear GI Model](#linear-gi-model)
6. [Interaction Classification](#interaction-classification)
7. [Prediction Framework](#prediction-framework)
8. [Statistical Validation](#statistical-validation)

---

## Normalization Methods

### Problem Statement

**Challenge:** Single-cell RNA-seq data has multiple sources of technical variation that obscure biological signal.

**Sources of Variation:**
1. **Library size:** Cells captured with different total UMI counts
2. **Batch effects:** Different sequencing lanes (gem groups) have systematic differences
3. **Cell cycle:** Dominates transcriptional variation
4. **Dropout:** Stochastic zeros in sparse scRNA-seq data

### UMI Equalization

**Purpose:** Account for differences in library size (sequencing depth).

**Algorithm:**
```
For each cell i:
1. Calculate total UMI: U_i = Σ_j X_ij
2. Calculate scaling factor: s_i = U_median / U_i
3. Normalize expression: X'_ij = X_ij × s_i
```

**Mathematical Formulation:**
$$X'_{ij} = X_{ij} \times \frac{\text{median}(U)}{\sum_{j=1}^{G} X_{ij}}$$

Where:
- X_ij = raw UMI count for gene j in cell i
- X'_ij = normalized expression
- G = number of genes

**Properties:**
- Preserves relative abundances within cells
- Makes cells comparable across library sizes
- Linear transformation (maintains zeros)

**Limitations:**
- Assumes compositional equivalence (total mRNA pool same)
- Can amplify noise in low-UMI cells
- Doesn't address batch effects

### Gem-Group Control Normalization

**Purpose:** Remove batch effects AND normalize to unperturbed baseline simultaneously.

**Algorithm (per gem group g):**
```
1. UMI Equalization:
   - Normalize all cells to median_UMI
   - Normalize control cells to same median_UMI

2. Calculate control statistics:
   - μ_g,j = mean(X'_control,j)  for gene j
   - σ_g,j = std(X'_control,j)   for gene j

3. Z-score normalization:
   - Z_gij = (X'_gij - μ_g,j) / σ_g,j
```

**Mathematical Formulation:**
$$Z_{gij} = \frac{X'_{gij} - \mu_{g,j}}{\sigma_{g,j}}$$

Where:
- g = gem group (sequencing lane)
- i = cell
- j = gene
- μ_g,j = control mean for gene j in gem group g
- σ_g,j = control standard deviation

**Properties:**
- Z-scores interpretable as "number of standard deviations from control"
- Removes batch effects (each gem group normalized separately)
- Centers control distribution at 0, scales to unit variance
- Perturbed cells scored relative to unperturbed baseline

**Code Implementation (expression_normalization.py:209-252):**
```python
def normalize_to_gemgroup_control(pop, control_cells, median_umi_count=None, **kwargs):
    # 1. Calculate global median UMI
    if median_umi_count is None:
        median_umi_count = pop.where(cells=control_cells).sum(axis=1).median()

    # 2. For each gem group:
    for i, gemgroup_pop, gemgroup_control_pop in groupby('gem_group'):
        # 3. Normalize both to same UMI count
        normalized = normalize_matrix_to_control(
            gemgroup_pop,
            gemgroup_control_pop,
            median_umi_count=median_umi_count
        )

    # 4. Merge all gem groups
    return pd.concat(gem_group_matrices).loc[pop.matrix.index]
```

**Why This Matters:**
- **Critical for multi-lane experiments** (Norman et al. used 8 lanes)
- Controls batch effects while maintaining biological signal
- Validated: improves clustering, reduces technical variation

### Log Normalization (Alternative)

**Purpose:** Variance stabilization for visualization/PCA.

**Algorithm:**
```
1. UMI equalize (optional)
2. Log transform: Y_ij = log₂(X'_ij + 1)
```

**Mathematical Formulation:**
$$Y_{ij} = \log_2(X'_{ij} + 1)$$

**Properties:**
- Reduces dynamic range
- Approximates log-normal distribution
- Pseudocount (+1) handles zeros

**When Used:**
- Standard scRNA-seq pipelines (Seurat, Scanpy)
- PCA/ICA dimensionality reduction
- **Not used in Norman et al. main analysis** (Z-score preferred)

### Z-Score Normalization (Population-Wide)

**Alternative to gem-group approach:**
```
1. UMI equalize
2. Z-score each gene across all cells:
   Z_ij = (X'_ij - μ_j) / σ_j
```

**Difference from Gem-Group:**
- Uses population mean/std instead of control
- Single global transformation (no batch correction)
- **Not used in Norman et al.** (gem-group preferred for batch correction)

---

## Differential Expression Testing

### Kolmogorov-Smirnov Test

**Purpose:** Identify genes with different expression distributions between perturbed and control cells.

**Null Hypothesis (H₀):**
Distributions of gene j in perturbation and control are identical.

**Test Statistic:**
$$D = \max_x |F_{\text{pert}}(x) - F_{\text{control}}(x)|$$

Where:
- F_pert(x) = empirical CDF of perturbed cells
- F_control(x) = empirical CDF of control cells
- D = maximum vertical distance between CDFs

**Properties:**
1. **Non-parametric:** No distributional assumptions
2. **Sensitive to any difference:** Location, scale, shape
3. **Two-sample test:** Compares distributions directly

**Implementation (differential_expression.py:79-120):**
```python
def ks_de(pop, key, control_cells, genes=None, normalized=False,
          n_jobs=1, alpha=0.05, multi_method='fdr_by'):

    # 1. Extract control expression
    control_matrix = pop.where(cells=control_cells, genes=genes, normalized=normalized)

    # 2. Group cells by perturbation
    subpops = pop.groupby(key, cells=cells, genes=genes, normalized=normalized)

    # 3. Parallel KS test for each perturbation × gene
    out = Parallel(n_jobs=n_jobs)(
        delayed(_ks_compare_pops)(subpop, control_matrix, name)
        for name, subpop in subpops
    )

    # 4. Multiple testing correction
    adj_ps = ps.apply(lambda x: _multi_test_correct(x, alpha, multi_method))

    return Ks, ps, adj_ps
```

**Per-Gene Test:**
```python
def _ks_compare_pops(perturbed_matrix, control_matrix, name=None):
    KS_stats = dict()
    p_stats = dict()

    for gene_id in perturbed_matrix.columns:
        KS, p = ks_2samp(
            perturbed_matrix[gene_id],
            control_matrix[gene_id]
        )
        KS_stats[gene_id] = KS
        p_stats[gene_id] = p

    return pd.Series(KS_stats, name=name), pd.Series(p_stats, name=name)
```

**Norman et al. Parameters:**
- **α = 0.001** (very stringent threshold)
- **Correction:** Benjamini-Yekutieli FDR ('fdr_by')
- **Normalized:** True (use gem-group normalized data)
- **Genes:** mean > 0.25 (filter low-expression genes)

**Interpretation:**
- **KS statistic:** Magnitude of distribution difference (0 to 1)
- **Adjusted p-value < 0.001:** Gene is differentially expressed
- **Count:** Number of DE genes per perturbation = phenotypic "strength"

### Anderson-Darling Test (Alternative)

**Purpose:** More sensitive to tail differences than KS.

**Test Statistic:**
$$A^2 = \int_{-\infty}^{\infty} \frac{[F_{\text{pert}}(x) - F_{\text{control}}(x)]^2}{F(x)(1-F(x))} dF(x)$$

**Properties:**
- Weights tails more heavily
- More powerful for detecting scale differences
- Also non-parametric

**Implementation (differential_expression.py:122-140):**
```python
def ad_de(pop, key, control_cells, ...):
    # Same structure as ks_de, but uses anderson_ksamp() instead
    AD, _, p = anderson_ksamp([perturbed[gene], control[gene]])
```

**When to Use:**
- Alternative to KS test
- Validation of KS results
- **Not primary method in Norman et al.**

### Multiple Testing Correction

**Problem:** Testing thousands of genes inflates false positive rate.

**Benjamini-Yekutieli FDR:**
```
For p-values p₁, p₂, ..., p_m sorted in ascending order:
1. Find largest i such that: p_i ≤ (i/m) × α / C(m)
2. Where C(m) = Σ_{k=1}^m (1/k) ≈ log(m) + 0.577
3. Reject H₀ for all j ≤ i
```

**Properties:**
- Controls FDR under arbitrary dependence
- More conservative than Benjamini-Hochberg
- Appropriate for correlated genes

**Implementation:**
```python
from statsmodels.stats.multitest import multipletests

def _multi_test_correct(p, alpha, multi_method='fdr_by'):
    _, corr_p_values, _, _ = multipletests(p, alpha=alpha, method=multi_method)
    return corr_p_values
```

**Norman et al. Choice:**
- **Method:** 'fdr_by' (Benjamini-Yekutieli)
- **Alpha:** 0.001
- **Rationale:** Conservative, accounts for gene correlation

---

## Cell Cycle Regression

### Problem Statement

**Challenge:** Cell cycle phase dominates transcriptional variation, masking perturbation effects.

**Solution:** Score cells for cell cycle phase, then regress out.

### Cell Cycle Scoring

**Algorithm:**
```
For each cell i and phase p (G1-S, S, G2-M, M, M-G1):
1. Extract expression of phase marker genes
2. Log-transform: Y_ij = log₂(X_ij + 1)
3. Sum across genes: S_ip = Σ_j Y_ij  (j in phase p markers)
4. Z-score across cells: Z_ip = (S_ip - μ_p) / σ_p
```

**Mathematical Formulation:**
$$Z_{ip} = \frac{\sum_{j \in P_p} \log_2(X_{ij} + 1) - \mu_p}{\sigma_p}$$

Where:
- P_p = set of marker genes for phase p
- μ_p = mean score for phase p across all cells
- σ_p = standard deviation of scores

**Phase Assignment:**
```
For each cell i:
1. Compute correlation with canonical phase vectors:
   - G1-S: [1, 0, 0, 0, 0]
   - S:    [0, 1, 0, 0, 0]
   - G2-M: [0, 0, 1, 0, 0]
   - M:    [0, 0, 0, 1, 0]
   - M-G1: [0, 0, 0, 0, 1]

2. Assign phase = argmax(correlation)

3. Estimate progress within phase:
   progress = score_previous_phase - score_next_phase
```

**Implementation (cell_cycle.py:137-193):**
```python
def get_cell_phase(pop, gene_list=None, refine=False, threshold=0):
    # 1. Get marker gene lists (default or custom)
    if gene_list is None:
        cell_phase_genes = get_cell_phase_genes(pop, refine=True, threshold=0.3)

    # 2. Score each phase
    phase_scores = pd.DataFrame(batch_group_score(pop, cell_phase_genes))

    # 3. Z-normalize scores (row-wise)
    normalized_scores = phase_scores.sub(phase_scores.mean(axis=1), axis=0).div(...)

    # 4. Correlate with canonical vectors
    cell_cycle_scores = normalized_scores_corr.corr()[...].transpose()

    # 5. Assign phase = argmax(correlation)
    cell_cycle_scores['cell_cycle_phase'] = cell_cycle_scores.idxmax(axis=1)

    # 6. Estimate progress
    cell_cycle_scores['cell_cycle_progress'] = cell_cycle_scores.apply(progress_ratio, ...)

    return cell_cycle_scores
```

### Regression (Conceptual)

**Not explicitly implemented, but conceptually:**
```
For each gene j:
1. Fit linear model: X_ij = β₀ + β₁ * CycleScore_i + ε_ij
2. Residual: ε_ij = X_ij - (β₀ + β₁ * CycleScore_i)
3. Use residuals for downstream analysis
```

**In Practice:**
- Cell cycle scores added as metadata
- Can be regressed out in differential expression
- Or cells stratified by phase for analysis

---

## Dimensionality Reduction

### UMAP (Uniform Manifold Approximation and Projection)

**Purpose:** Project high-dimensional transcriptional data to 2D for visualization.

**Algorithm Overview:**
1. **Construct k-nearest neighbor graph** in high-dimensional space
2. **Optimize low-dimensional layout** preserving local and global structure

**Mathematical Foundation:**

**Step 1: Fuzzy Simplicial Set Construction**
```
For each cell i:
1. Find k nearest neighbors
2. Calculate pairwise distances d_ij
3. Define fuzzy membership: w_ij = exp(-(d_ij - ρ_i) / σ_i)
   Where ρ_i = distance to nearest neighbor
         σ_i = normalization for k neighbors
```

**Step 2: Optimize Low-Dimensional Embedding**
```
Minimize cross-entropy between high- and low-dimensional distributions:
CE = Σ_ij [w_ij log(w_ij / v_ij) + (1-w_ij) log((1-w_ij) / (1-v_ij))]

Where v_ij = 1 / (1 + a * ||y_i - y_j||²^(2b))  (low-dim probability)
      y_i, y_j = 2D coordinates
      a, b = hyperparameters
```

**Properties:**
1. **Preserves local structure:** Nearby points in high-D stay nearby in low-D
2. **Preserves global structure:** Better than t-SNE
3. **Fast:** Uses stochastic gradient descent

**Norman et al. Implementation:**
```python
from perturbseq import PCAUMAPReducer

# PCA (50 dims) → UMAP (2 dims)
umap = PCAUMAPReducer(
    n_components=50,      # PCA dimensions
    metric='correlation',  # Distance metric
    n_neighbors=15,       # Local neighborhood size
    random_state=42       # Reproducibility
)

coords = pop.fit_transform(umap, genes='mean > 0.5', normalized=True)
```

**Hyperparameters:**
- **n_neighbors:** Local neighborhood size (10-50)
  - Smaller: emphasizes local structure
  - Larger: emphasizes global structure
- **metric:** Distance measure
  - 'euclidean': L2 distance
  - 'correlation': 1 - Pearson correlation (used in Norman et al.)
- **min_dist:** Minimum distance in low-D (0.01-0.5)
  - Smaller: tighter clusters
  - Larger: more spread out

**Advantages:**
- Preserves manifold structure
- Scalable to large datasets
- Deterministic (with fixed random_state)

**Limitations:**
- Sensitive to hyperparameters
- Distances in 2D not directly interpretable
- Can create artifacts (false clusters)

### HDBSCAN Clustering

**Purpose:** Identify stable clusters in UMAP projection.

**Algorithm:**
1. Construct minimum spanning tree of data
2. Identify clusters as regions of high density
3. Extract hierarchical clustering
4. Select stable clusters based on persistence

**Properties:**
- Density-based (doesn't assume spherical clusters)
- Hierarchical (multi-scale)
- Automatic cluster number detection
- Noise point identification

**Norman et al. Use:**
- Applied to UMAP coordinates of 287 mean profiles
- Identified:
  - Cell cycle arrest cluster
  - Erythroid differentiation cluster
  - Granulocytic differentiation cluster
  - Megakaryocytic priming cluster

### PCA (Optional Preprocessing)

**Purpose:** Reduce dimensionality before UMAP (speeds up, denoises).

**Algorithm:**
```
1. Center data: X_centered = X - mean(X)
2. Compute covariance: C = (1/n) X_centered^T X_centered
3. Eigen-decomposition: C = V Λ V^T
4. Project: Z = X_centered V_k  (keep top k eigenvectors)
```

**Properties:**
- Linear transformation
- Orthogonal components (uncorrelated)
- Ordered by variance explained

**Norman et al. Use:**
- 50 principal components
- Input to UMAP (dimension reduction 20,000 → 50 → 2)
- Improves speed and stability

---

## Linear GI Model

### Model Formulation

**Goal:** Decompose double perturbation effect into single perturbation contributions.

**Linear Regression Model:**
$$\delta_{ab} = c_1 \delta_a + c_2 \delta_b + \epsilon$$

Where:
- δ_ab = perturbation vector for double perturbation (genes × 1)
- δ_a = perturbation vector for gene A alone
- δ_b = perturbation vector for gene B alone
- c₁, c₂ = coefficients (scalars)
- ε = residual vector

**Solving for Coefficients:**
```
Ordinary Least Squares (OLS):
1. Construct design matrix: X = [δ_a, δ_b]  (genes × 2)
2. Target vector: y = δ_ab  (genes × 1)
3. Solve: (c₁, c₂) = (X^T X)^(-1) X^T y
```

**Matrix Form:**
$$\begin{bmatrix} c_1 \\ c_2 \end{bmatrix} = \begin{bmatrix} \delta_a^T \delta_a & \delta_a^T \delta_b \\ \delta_b^T \delta_a & \delta_b^T \delta_b \end{bmatrix}^{-1} \begin{bmatrix} \delta_a^T \delta_{ab} \\ \delta_b^T \delta_{ab} \end{bmatrix}$$

**Goodness of Fit:**
$$R^2 = 1 - \frac{\sum_i \epsilon_i^2}{\sum_i (\delta_{ab,i} - \bar{\delta}_{ab})^2}$$

**Interpretation:**
- R² = 1: Perfect linear combination (purely additive)
- R² = 0: No linear relationship
- **Norman et al.:** Mean R² = 0.71 (71% variance explained)

### Interaction Metrics

**1. Coefficient Asymmetry:**
$$A = \frac{c_1 - c_2}{c_1 + c_2}$$

**Interpretation:**
- A ≈ 0: Symmetric (both perturbations contribute equally)
- A > 0: Perturbation A dominates
- A < 0: Perturbation B dominates
- **Biological meaning:** Epistasis (one masks the other)

**2. Coefficient Magnitude:**
$$M = \frac{c_1 + c_2}{2}$$

**Interpretation:**
- M ≈ 1: Additive (no amplification)
- M > 1: Synergistic (amplification)
- M < 1: Suppressive (attenuation)

**3. Residual Norm:**
$$D = \frac{||\epsilon||}{||\delta_{ab}||}$$

**Interpretation:**
- D ≈ 0: Well-explained by linear model
- D large: Neomorphic (novel phenotype)
- **Biological meaning:** Non-linear interactions

### Example Calculations

**Additive Interaction:**
```
δ_a = [1, 0, 0]
δ_b = [0, 1, 0]
δ_ab = [1, 1, 0]

Fit: δ_ab ≈ 1.0 * δ_a + 1.0 * δ_b
c₁ = 1.0, c₂ = 1.0, R² = 1.0
A = 0 (symmetric), M = 1 (additive), D = 0
```

**Epistatic Interaction:**
```
δ_a = [1, 0, 0]
δ_b = [0, 1, 0]
δ_ab = [0, 1, 0]  (B masks A)

Fit: δ_ab ≈ 0.0 * δ_a + 1.0 * δ_b
c₁ = 0.0, c₂ = 1.0, R² = 1.0
A = -1.0 (B dominates), M = 0.5, D = 0
```

**Synergistic Interaction:**
```
δ_a = [1, 0, 0]
δ_b = [0, 1, 0]
δ_ab = [1.5, 1.5, 0]  (amplified)

Fit: δ_ab ≈ 1.5 * δ_a + 1.5 * δ_b
c₁ = 1.5, c₂ = 1.5, R² = 1.0
A = 0 (symmetric), M = 1.5 (synergy), D = 0
```

**Neomorphic Interaction:**
```
δ_a = [1, 0, 0]
δ_b = [0, 1, 0]
δ_ab = [0, 0, 1]  (novel phenotype)

Fit: δ_ab ≈ 0.0 * δ_a + 0.0 * δ_b + ε
c₁ = 0.0, c₂ = 0.0, R² = 0.0
D = 1.0 (large residual)
```

### Pathway Ordering

**Concept:** Asymmetric coefficients reveal linear pathways.

**Example: DUSP9 → MAPK1 → ETS2**

```
DUSP9 + MAPK1:
  Fit: δ_DUSP9,MAPK1 ≈ 0.2 * δ_DUSP9 + 0.8 * δ_MAPK1
  Interpretation: MAPK1 downstream of DUSP9 (MAPK1 dominates)

MAPK1 + ETS2:
  Fit: δ_MAPK1,ETS2 ≈ 0.3 * δ_MAPK1 + 0.7 * δ_ETS2
  Interpretation: ETS2 downstream of MAPK1 (ETS2 dominates)

DUSP9 + ETS2:
  Fit: δ_DUSP9,ETS2 ≈ 0.1 * δ_DUSP9 + 0.9 * δ_ETS2
  Interpretation: ETS2 downstream of DUSP9 (ETS2 dominates)

Inferred pathway: DUSP9 → MAPK1 → ETS2
```

**Biological Validation:**
- DUSP9 is MAPK phosphatase (inhibits MAPK1)
- MAPK1 is kinase (activates ETS2)
- ETS2 is transcription factor (downstream effector)

---

## Interaction Classification

### Decision Tree

```
Is R² high (> 0.5)?
├─ Yes: Linear model fits well
│   ├─ Is |A| > threshold (e.g., 0.3)?
│   │   ├─ Yes: EPISTASIS (asymmetric)
│   │   └─ No: Symmetric
│   │       ├─ Is M > 1 + threshold?
│   │       │   └─ Yes: SYNERGY
│   │       └─ Is M < 1 - threshold?
│   │           └─ Yes: SUPPRESSION
│   └─ Otherwise: ADDITIVE
└─ No: R² low
    └─ Is D high?
        └─ Yes: NEOMORPHIC (novel phenotype)
```

### Classification Rules

**1. Epistasis:**
- **Condition:** R² > 0.5 AND |A| > 0.3
- **Meaning:** One perturbation masks the other
- **Example:** Downstream gene in linear pathway

**2. Suppression:**
- **Condition:** R² > 0.5 AND M < 0.7
- **Meaning:** Mutual attenuation
- **Example:** Opposing differentiation programs

**3. Synergy:**
- **Condition:** R² > 0.5 AND M > 1.3
- **Meaning:** Amplified effects
- **Example:** CBL + CNN1 → erythroid differentiation

**4. Additive:**
- **Condition:** R² > 0.5 AND 0.7 < M < 1.3 AND |A| < 0.3
- **Meaning:** Independent pathways
- **Example:** Unrelated perturbations

**5. Neomorphic:**
- **Condition:** R² < 0.5 OR D > threshold
- **Meaning:** Novel phenotype not predicted by singles
- **Example:** Emergent cell state

### Continuous Classification

**Alternative to discrete categories:**
- Treat A, M, D as continuous features
- Enables gradient of interaction types
- More informative than binary classification

**Visualization:**
- Plot c₁ vs c₂ (coefficient space)
- Diagonal = additive
- Off-diagonal = asymmetric (epistasis)
- Distance from origin = magnitude

---

## Prediction Framework

### Matrix Factorization with Side Information

**Goal:** Predict unobserved GI scores using measured interactions + transcriptional similarity.

**Problem Setup:**
- **Interaction matrix:** Y (genes × genes)
  - Y_ab = GI score for genes a and b
  - Missing entries for unobserved pairs
- **Side information:** Transcriptional similarity S (genes × genes)
  - S_ab = correlation of perturbation profiles

**Model:**
$$Y_{ab} \approx \mathbf{u}_a^T \mathbf{v}_b + \lambda S_{ab}$$

Where:
- u_a, v_b = latent factor vectors (k dimensions)
- λ = weight on side information
- S_ab = transcriptional similarity (correlation)

**Optimization:**
```
Minimize:
L = Σ_(a,b) observed [(Y_ab - u_a^T v_b - λ S_ab)²] +
    α (||u_a||² + ||v_b||²)

Subject to: Non-negativity constraints (optional)
```

**Algorithm (Alternating Least Squares):**
```
1. Initialize u_a, v_b randomly
2. Repeat until convergence:
   a. Fix v, update u: u_a = argmin L
   b. Fix u, update v: v_b = argmin L
3. Predict: Ŷ_ab = u_a^T v_b + λ S_ab
```

**Transcriptional Similarity (S):**
```
For each gene pair (a, b):
1. Extract perturbation profiles: δ_a, δ_b
2. Calculate Pearson correlation: S_ab = corr(δ_a, δ_b)
```

**Interpretation:**
- Similar transcriptional profiles → similar GIs
- Latent factors capture patterns not captured by similarity alone
- λ balances data-driven (u^T v) vs similarity-based (S) predictions

### Validation Strategy

**10% Sampling:**
```
1. Randomly sample 10% of measured GI scores
2. Treat remaining 90% as unobserved
3. Train model on 10%
4. Predict 90%
5. Evaluate: Spearman ρ ≈ 0.5
```

**Performance:**
- **Spearman correlation:** ρ ≈ 0.5
- **Interpretation:** Moderate but useful correlation
- **Implication:** Can reduce experimental burden 10-fold

**Structure Preservation:**
- Predicted GI map maintains gross structure
- Cluster relationships preserved
- Weak/rare interactions less accurate

---

## Statistical Validation

### Permutation Tests

**Purpose:** Test significance of observed patterns against null.

**Procedure:**
```
1. Compute test statistic on real data: T_obs
2. Permute labels N times (e.g., N = 1000)
3. Compute T_perm,i for each permutation
4. P-value: p = (# of T_perm ≥ T_obs) / N
```

**Applications:**
- Cluster stability
- Coefficient significance
- Model R² significance

### Bootstrapping

**Purpose:** Estimate confidence intervals for parameters.

**Procedure:**
```
1. Resample cells with replacement
2. Recompute statistic (e.g., c₁, c₂, R²)
3. Repeat B times (e.g., B = 1000)
4. CI: [percentile(2.5), percentile(97.5)]
```

**Applications:**
- Coefficient uncertainty
- R² variability
- Prediction accuracy intervals

### Downsampling Analysis

**Purpose:** Determine minimum cell number required.

**Procedure:**
```
For n_cells = 10, 20, 50, 100, 200, 500:
1. Subsample to n_cells per condition
2. Recompute analysis (DE, model, etc.)
3. Evaluate accuracy vs full dataset
```

**Norman et al. Results:**
- **50 cells sufficient** for robust results
- DE gene counts correlate well (ρ > 0.9)
- Model R² stable
- **Implication:** Can scale to genome-wide with ~1M cells

---

## Statistical Assumptions and Limitations

### Assumptions

1. **Independence:**
   - Assumption: Cells are independent samples
   - Reality: Potential clonal structure, technical replicates
   - **Impact:** May underestimate variance

2. **Linearity:**
   - Assumption: Double perturbations decompose linearly
   - Reality: Non-linear interactions exist (R² = 0.71 mean)
   - **Impact:** 29% variance unexplained, complex GIs misclassified

3. **Gaussian Errors:**
   - Assumption: Residuals ε ~ N(0, σ²)
   - Reality: scRNA-seq has zero-inflation, non-Gaussian
   - **Impact:** KS test robust (non-parametric), but model interpretation affected

4. **Stationarity:**
   - Assumption: Cells at steady-state after perturbation
   - Reality: Transient dynamics, heterogeneity
   - **Impact:** Captures endpoint, misses temporal order

### Limitations

1. **Multiple Testing Burden:**
   - Testing ~20,000 genes × 287 conditions
   - Even with FDR correction, some false positives
   - **Mitigation:** Very stringent α = 0.001

2. **Low Statistical Power:**
   - Median 273 cells per condition
   - Sparse scRNA-seq data (dropout)
   - **Impact:** Weak effects may be missed

3. **Model Selection:**
   - Linear model may be mis-specified
   - No systematic comparison to alternatives (polynomial, interaction terms)
   - **Impact:** Unknown if linear is optimal

4. **Prediction Accuracy:**
   - Spearman ρ = 0.5 is moderate
   - Large errors for individual predictions
   - **Impact:** Not sufficient for confident prediction without validation

---

## Summary: Mathematical & Statistical Methods

**Normalization:**
- Gem-group control normalization removes batch effects
- Z-scores interpretable as deviation from control
- Validated: improves clustering, reduces technical variation

**Differential Expression:**
- Kolmogorov-Smirnov test (non-parametric, robust)
- Benjamini-Yekutieli FDR (conservative, α = 0.001)
- Validated: identifies known marker genes

**Cell Cycle:**
- 167 marker genes, phase-specific scoring
- Correlation-based phase assignment
- Regressed out to reveal perturbation effects

**Dimensionality Reduction:**
- UMAP preserves manifold structure
- HDBSCAN identifies stable clusters
- PCA preprocessing (50 dims) improves speed

**GI Model:**
- Linear regression: δ_ab = c₁δ_a + c₂δ_b + ε
- R² = 0.71 (explains 71% of variance)
- Coefficients (c₁, c₂) classify interaction types
- Asymmetry reveals pathway order

**Prediction:**
- Matrix factorization with transcriptional similarity
- 10% sampling predicts 90% (ρ ≈ 0.5)
- Enables scaling to genome-wide

**Strengths:**
- Robust statistical methods (non-parametric tests)
- Batch correction (gem-group normalization)
- Interpretable models (linear regression)
- Scalable prediction framework

**Limitations:**
- Linear model explains 71% (29% unexplained)
- Moderate prediction accuracy (ρ = 0.5)
- Assumptions may not hold (independence, linearity)
- Multiple testing burden (even with correction)

---

**Report Section:** 3 of 7
**Next:** 04_COMPUTATIONAL_IMPLEMENTATION.md
