# 5. Comparison Framework for Perturb-seq Approaches

## 5.1 Overview

This framework provides standardized criteria for evaluating and comparing different approaches to processing and analyzing perturbation-based single-cell RNA-seq data. It enables objective assessment of methods like the Norman et al. (2019) approach against alternative strategies in the field.

---

## 5.2 Standardized Evaluation Criteria

### 5.2.1 Primary Evaluation Dimensions

**A. Biological Insight Quality**
- **Phenotype Resolution**: Granularity of phenotypic characterization
- **Mechanistic Depth**: Ability to infer causal pathways and regulatory relationships
- **Cell State Sensitivity**: Detection of rare or transient cell states
- **Functional Annotation**: Direct connection to biological function vs. proxy measures

**B. Statistical Rigor**
- **Multiple Testing Correction**: How the method addresses false discovery rates
- **Power Analysis**: Sample size requirements for reliable detection
- **Effect Size Quantification**: Measurement precision and dynamic range
- **Confidence Intervals**: Uncertainty quantification for predictions
- **Null Model Appropriateness**: How well control distributions match biological reality

**C. Scalability**
- **Throughput**: Number of perturbations testable in a single experiment
- **Cost per Condition**: Economic feasibility for large screens
- **Computational Efficiency**: Runtime and memory requirements
- **Data Storage**: Volume of data generated and retention needs

**D. Generalizability**
- **Cell Type Portability**: Applicability across different cell types
- **Perturbation Type Flexibility**: Works with CRISPRi/a/ko, other modalities
- **Cross-Species Translation**: Mouse → Human or other organisms
- **Experimental Condition Robustness**: Sensitivity to culture conditions, reagent quality

**E. Technical Complexity**
- **Experimental Protocol Difficulty**: Skill level and equipment requirements
- **Library Construction**: Cloning steps, QC checkpoints
- **Computational Analysis Barrier**: Programming expertise needed
- **Reproducibility**: Consistency across labs and replicate experiments

**F. Data Quality**
- **Transcriptome Coverage**: Genes detected per cell
- **Technical Noise**: Batch effects, doublet rates, ambient RNA contamination
- **Cell Recovery**: Viable cells captured per condition
- **Assignment Accuracy**: Correct perturbation identity calling

**G. Prediction Capability**
- **Genetic Interaction Detection**: Sensitivity to epistasis
- **Generalization**: Accuracy on held-out perturbation combinations
- **Interpretability**: Whether predictions explain *why* a phenotype occurs
- **Actionability**: Can predictions guide experimental follow-up?

---

## 5.3 Quantitative Metrics Table

### 5.3.1 Norman et al. (2019) Benchmark Metrics

| Metric Category | Specific Measure | Norman et al. Value | Evaluation Context |
|----------------|-----------------|-------------------|-------------------|
| **Throughput** | Perturbations per experiment | 287 conditions | 110K cells total |
| | Cells per condition (median) | ~300-400 cells | Sufficient for robust statistics |
| | Unique guide pairs tested | 32 double perturbations | Limited combinatorial coverage |
| **Detection Sensitivity** | Differential genes (median, KS p<0.01) | ~100-500 per perturbation | Varies by target strength |
| | Minimum effect size detectable | ~0.3 log2FC at 80% power | Based on K562 variability |
| | GI detection threshold | \|residual\| > 2 SD | Conservative cutoff |
| **Predictive Performance** | Transcriptional signature R² | 0.71 | Within-screen cross-validation |
| | GI prediction correlation (ρ) | 0.50 | Held-out double perturbations |
| | Cross-validation error (RMSE) | ~1.2 Z-score units | Linear model residual |
| **Data Quality** | Median genes/cell | ~2,500 | Standard for 10X v2 |
| | Median UMI/cell | ~7,000 | Adequate depth |
| | Doublet rate (estimated) | <5% | Typical for 10X workflow |
| | Cell cycle phase calling accuracy | >90% | Based on 167 marker genes |
| **Computational Cost** | PCA + UMAP runtime (110K cells) | ~10 minutes | Standard hardware |
| | DE testing (287 conditions) | ~1 hour | Parallelizable |
| | Matrix factorization training | ~5 minutes | Sklearn NMF |
| **Economic Cost** | 10X reagent cost per cell | ~$0.50 | Commercial pricing (2019) |
| | Guide library synthesis | ~$5,000 | One-time cost |
| | Total experiment cost (estimate) | ~$80,000 | Includes sequencing, labor |
| **Reproducibility** | Replicate correlation (biological) | R² > 0.85 | Between independent sorts |
| | Batch correction effectiveness | Z ~ N(0,1) per gem group | Normalized via controls |

### 5.3.2 Comparison with Alternative Approaches

| Approach | Throughput | Phenotype Richness | Cost/Condition | GI Detection | Generalizability |
|----------|-----------|-------------------|----------------|-------------|-----------------|
| **Norman et al. Perturb-seq** | ★★★☆☆ (287) | ★★★★★ (full transcriptome) | ★★☆☆☆ ($280/cond) | ★★★★☆ (linear model) | ★★☆☆☆ (K562-specific) |
| **CRISPR Fitness Screens** | ★★★★★ (genome-wide) | ★☆☆☆☆ (growth only) | ★★★★★ ($1-5/cond) | ★★★☆☆ (fitness epistasis) | ★★★★☆ (many cell types) |
| **Bulk Perturb-seq** | ★★★★☆ (1000s) | ★★★☆☆ (population avg) | ★★★★☆ ($20-50/cond) | ★★★☆☆ (averaged signal) | ★★★☆☆ (culture-dependent) |
| **CROP-seq (Datlinger 2017)** | ★★★☆☆ (similar) | ★★★★★ (single-cell) | ★★☆☆☆ (similar) | ★★★★☆ (similar) | ★★☆☆☆ (demonstrated in T cells) |
| **Optical Pooled Screens (OPS)** | ★★☆☆☆ (100s) | ★★★★☆ (imaging + RNA) | ★☆☆☆☆ (very high) | ★★★☆☆ (limited data) | ★★☆☆☆ (specialized setup) |
| **ECCITE-seq (Mimitou 2019)** | ★★★☆☆ (flexible) | ★★★★★ (RNA + protein) | ★★☆☆☆ (antibodies add cost) | ★★★★☆ (multimodal) | ★★★☆☆ (requires antibody panels) |
| **Microwell-seq Perturbations** | ★★★★☆ (high throughput) | ★★★★☆ (good coverage) | ★★★★☆ (lower cost) | ★★★☆☆ (fewer tools) | ★★★☆☆ (less validated) |

---

## 5.4 Decision Framework: Selecting the Right Approach

### 5.4.1 Decision Tree for Method Selection

```
START: What is your primary research question?

├─ "Which genes regulate a specific biological process?"
│  ├─ Budget: High → Norman et al. Perturb-seq (rich phenotyping)
│  ├─ Budget: Medium → Bulk Perturb-seq (population-level)
│  └─ Budget: Low → CRISPR fitness screen (growth proxy)
│
├─ "What are the genetic interactions in my pathway?"
│  ├─ Need mechanistic insight? YES → Norman et al. Perturb-seq ★★★★★
│  ├─ Large combinatorial space? → Fitness screens (if growth-relevant)
│  └─ Protein-level interactions? → ECCITE-seq (add surface markers)
│
├─ "How do perturbations affect cell state transitions?"
│  ├─ Temporal dynamics important? → Time-series Perturb-seq
│  ├─ Spatial context important? → Optical pooled screens
│  └─ Standard differentiation? → Norman approach (validated in K562)
│
├─ "Genome-wide screen for phenotype of interest"
│  ├─ Phenotype = growth/survival → Fitness screen ★★★★★
│  ├─ Phenotype = transcriptional → Bulk Perturb-seq
│  └─ Phenotype = heterogeneous → Single-cell Perturb-seq (if feasible)
│
└─ "Validate predictions from computational models"
   ├─ Specific hypotheses (<50 tests) → Arrayed validation (bulk RNA-seq)
   ├─ Pathway-level validation → Targeted Perturb-seq panel
   └─ Interaction network → Norman et al. approach
```

### 5.4.2 Use Case: When Norman et al. Approach is Optimal

**Ideal Scenarios:**
1. **Pathway Dissection**: You have 20-50 candidate genes in a pathway and want to understand regulatory relationships
2. **GI Mapping**: Need to measure pairwise epistasis with transcriptional readout
3. **Cell Fate Decision**: Studying differentiation, pluripotency, or lineage commitment
4. **Mechanism Discovery**: Want to identify intermediate genes connecting perturbation to phenotype
5. **K562 Biology**: Specifically studying hematopoietic differentiation or leukemia

**When to Choose Alternatives:**
- **Genome-wide coverage needed** → Fitness screens
- **Very tight budget** → Bulk Perturb-seq or arrayed approaches
- **Non-hematopoietic cells** → Validate method transfer first, or use CROP-seq precedent
- **Protein-level phenotypes critical** → ECCITE-seq or imaging-based
- **Ultra-high throughput** → Combinatorial indexing methods

---

## 5.5 Benchmarking Framework

### 5.5.1 Standard Test Cases for Method Validation

To fairly compare Perturb-seq approaches, establish performance on standardized test cases:

**Test Case 1: Known Positive Controls**
- **Example**: MAPK pathway perturbations (KRAS, BRAF, MEK1/2, ERK1/2)
- **Expected**: Dose-dependent transcriptional response, known downstream targets (FOS, JUN, ETS family)
- **Metric**: Correlation of measured vs. expected fold-changes (R² should be >0.7)

**Test Case 2: Negative Controls**
- **Example**: Non-targeting guides, safe-harbor locus targeting (AAVS1)
- **Expected**: Null distribution indistinguishable from control cells
- **Metric**: False positive rate at p<0.01 should be ~1%

**Test Case 3: Known Genetic Interaction**
- **Example**: Synthetic lethality (e.g., BRCA1/2 + PARP inhibition analogs)
- **Expected**: Synergistic phenotype stronger than additive model
- **Metric**: GI score should exceed 2 SD from linear model

**Test Case 4: Dose-Response Relationship**
- **Example**: Titration of guide RNA concentration or MOI
- **Expected**: Monotonic relationship between perturbation strength and phenotype
- **Metric**: Spearman ρ > 0.8 for dose vs. effect

**Test Case 5: Cross-Platform Concordance**
- **Example**: Subset of perturbations measured by both single-cell and bulk RNA-seq
- **Expected**: High correlation of average single-cell profile vs. bulk
- **Metric**: Gene-level correlation R² > 0.85

### 5.5.2 Performance Benchmarking Protocol

**Step 1: Define Ground Truth**
- Use orthogonal validation (Western blot, qPCR, ChIP-seq) for subset of hits
- Curate literature-supported interactions as positive controls
- Establish null distribution from non-targeting and safe-harbor guides

**Step 2: Measure Core Metrics**
```python
# Pseudo-code for benchmark evaluation

def benchmark_perturbseq_method(dataset, ground_truth):
    results = {
        'sensitivity': true_positives / (true_positives + false_negatives),
        'specificity': true_negatives / (true_negatives + false_positives),
        'precision': true_positives / (true_positives + false_positives),
        'F1_score': 2 * (precision * sensitivity) / (precision + sensitivity),
        'AUC': roc_auc_score(ground_truth, predictions),
        'correlation': pearsonr(predicted_effects, measured_effects),
        'calibration': mean((predicted_CI_covers_true_value))
    }
    return results
```

**Step 3: Compare Against Baseline**
- **Baseline 1**: Bulk RNA-seq of same perturbations (population average)
- **Baseline 2**: Fitness screen (if growth-relevant phenotype)
- **Baseline 3**: Prior published method (CROP-seq, Perturb-seq variant)

**Step 4: Assess Reproducibility**
- Technical replicates: Same library, different days/batches
- Biological replicates: Independent library construction
- Inter-lab validation: Different labs, same protocol

**Expected Standards** (based on Norman et al.):
- Biological replicate correlation: R² > 0.85
- True positive recovery: >80% of known pathway members detected
- False discovery rate: <10% at nominal p<0.01
- Prediction accuracy: ρ > 0.5 for held-out combinations

---

## 5.6 Integration with Complementary Methods

### 5.6.1 Multi-Modal Integration Strategies

**A. Perturb-seq + Protein Measurements (ECCITE-seq)**
- **Rationale**: RNA may not reflect protein abundance (post-transcriptional regulation)
- **Example**: Measure surface markers (CD71, CD235a) alongside transcriptome for erythroid differentiation
- **Analysis**: Correlate protein vs. RNA, identify discordant hits for follow-up
- **Implementation**: Add TotalSeq antibodies to Norman et al. workflow

**B. Perturb-seq + ATAC-seq (Perturb-ATAC)**
- **Rationale**: Chromatin accessibility reveals regulatory mechanisms
- **Example**: Transcription factor perturbations → measure chromatin changes at target loci
- **Analysis**: Link TF binding sites (ATAC peaks) to differentially expressed genes
- **Implementation**: Combine guide capture with ATAC library prep (sci-ATAC or 10X Multiome)

**C. Perturb-seq + Imaging (Optical Pooled Screens)**
- **Rationale**: Morphology, localization, and cell-cell interactions not captured by RNA
- **Example**: Cytoskeletal regulators → measure cell shape, migration
- **Analysis**: Image features as additional phenotype dimensions
- **Implementation**: In situ sequencing to decode guide identity after imaging

**D. Perturb-seq + Lineage Tracing**
- **Rationale**: Track clonal dynamics and fate decisions over time
- **Example**: Measure how perturbations bias differentiation trajectories
- **Analysis**: Reconstruct lineage trees with perturbation labels
- **Implementation**: Expressed barcodes + guide readout (e.g., Larry + Perturb-seq)

### 5.6.2 Orthogonal Validation Hierarchy

**Tier 1: Computational Validation** (lowest cost, fastest)
- Cross-validation within Perturb-seq dataset
- Comparison to public databases (DEPMAP, GTEx, TCGA)
- Pathway enrichment analysis (GSEA, Reactome)
- **Norman et al. Example**: Matrix factorization cross-validation (ρ=0.5 for held-out pairs)

**Tier 2: In-Dataset Validation** (no additional experiments)
- Dose-response within experiment (multiple guide concentrations)
- Reciprocal perturbations (A→B vs. B→A should be consistent)
- Cell-autonomous vs. non-autonomous effects (single-cell resolution)
- **Norman et al. Example**: DUSP9→MAPK1→ETS2 pathway coherent across cells

**Tier 3: Low-Throughput Orthogonal Validation** (targeted, gold-standard)
- Western blot for protein-level confirmation
- qRT-PCR for specific gene expression
- Flow cytometry for surface marker changes
- Functional assays (growth, migration, differentiation)
- **Norman et al. Example**: CD71/CD235a flow cytometry for erythroid differentiation

**Tier 4: High-Throughput Orthogonal Validation** (different technology)
- Bulk RNA-seq of arrayed perturbations
- Pooled fitness screens (if growth-relevant)
- CyTOF for protein measurements
- **Norman et al. Example**: Could validate GI predictions with combinatorial fitness screen

**Tier 5: Mechanistic Validation** (proof of causality)
- ChIP-seq or CUT&RUN for direct TF binding
- CRISPR interference/activation at specific loci
- Rescue experiments (re-express gene, test phenotype reversal)
- **Norman et al. Example**: Future work could ChIP CBL or CNN1 to validate direct targets

### 5.6.3 Cost-Benefit Analysis for Validation

| Validation Tier | Cost/Hit | Turnaround Time | Information Gained | When to Use |
|----------------|----------|----------------|-------------------|------------|
| Computational | $0 | Hours | Prior support | All hits |
| In-dataset | $0 | Days | Internal consistency | Top 20% hits |
| Low-throughput orthogonal | $500-2000 | 1-2 weeks | Gold-standard confirmation | Top 5-10 hits |
| High-throughput orthogonal | $10K-50K | 1-2 months | Technology-independent | Entire hit set (if funded) |
| Mechanistic | $2K-10K/hit | 1-3 months | Causal proof | Top 1-3 hits for publication |

**Recommendation**: For a typical Perturb-seq screen (like Norman et al.), budget for:
- Computational validation: All hits
- In-dataset: Top quartile (~70 perturbations)
- Low-throughput: Top 10 hits
- High-throughput: Optional (if generalizing to other cell types)
- Mechanistic: 2-3 hits for detailed follow-up

---

## 5.7 Method Evolution and Future Directions

### 5.7.1 Improvements Since Norman et al. (2019)

**Technical Advances:**
1. **Higher throughput**: 10X v3 chemistry → 10-20K genes/cell (vs. 2-5K in 2019)
2. **Combinatorial indexing**: sci-Plex enables millions of cells per experiment
3. **Multi-guide vectors**: Simultaneous triple/quadruple perturbations (vs. mostly pairs)
4. **Direct capture**: Perturb-seq 2.0 eliminates PCR amplification bias
5. **Base editors**: Precise point mutations instead of activation/interference

**Analytical Advances:**
1. **Deep learning**: Neural networks replace linear models for GI prediction
2. **Causal inference**: Bayesian networks and DAG learning from perturbation data
3. **Trajectory analysis**: RNA velocity + perturbations for fate transitions
4. **Integration algorithms**: Seurat, Harmony for batch correction across screens

### 5.7.2 Emerging Alternative Paradigms

**Paradigm 1: Optical Pooled Screens (OPS)**
- **Innovation**: Combine imaging phenotypes with in situ sequencing
- **Advantage**: Morphology, localization, cell-cell interactions
- **Challenge**: Lower throughput, specialized equipment
- **Status**: Demonstrated in ~1000-perturbation screens (Wheeler et al. 2020)

**Paradigm 2: Infinite-Plex Screens**
- **Innovation**: Combinatorial indexing of cell hashing + Perturb-seq
- **Advantage**: Million-cell experiments, genome-wide coverage
- **Challenge**: Computational deconvolution, higher doublet rates
- **Status**: Proof-of-concept (Srivatsan et al. 2020)

**Paradigm 3: Prime Editing Screens**
- **Innovation**: Install specific mutations (not just activate/suppress)
- **Advantage**: Test variant effects (pharmacogenomics, saturation mutagenesis)
- **Challenge**: Editing efficiency, cell type compatibility
- **Status**: Early demonstrations (Erwood et al. 2022)

**Paradigm 4: Spatial Perturb-seq**
- **Innovation**: Maintain tissue architecture while perturbing and profiling
- **Advantage**: In situ interactions, niche effects
- **Challenge**: Technical complexity, cost
- **Status**: Conceptual (no published implementation yet)

### 5.7.3 Norman et al. Approach in 2025 Context

**Still Competitive For:**
- Mechanistic pathway dissection (100-500 gene panels)
- Genetic interaction mapping with transcriptional readout
- Cell fate decision studies in K562 or similar models
- Hypothesis-driven screens (not genome-wide discovery)

**Surpassed By Newer Methods For:**
- Genome-wide perturbation coverage → Infinite-Plex, sci-Plex
- Protein-level phenotypes → ECCITE-seq, CyTOF-based screens
- Spatial context → In situ methods (when they mature)
- Ultra-low cost → Bulk Perturb-seq or fitness screens

**Key Lesson**: Norman et al. established the *analytical framework* (normalization, GI modeling, prediction) that is now standard across Perturb-seq variants. The specific experimental implementation (10X + lentiviral guides) is one of many options, but the statistical approach is foundational.

---

## 5.8 Reporting Standards for Perturb-seq Studies

### 5.8.1 Minimum Information Checklist

To enable fair comparison across studies, report:

**Experimental Design:**
- [ ] Cell type, passage number, culture conditions
- [ ] Perturbation method (CRISPRa/i/ko, guide design)
- [ ] Library construction details (vector, viral titer, MOI)
- [ ] Number of cells per condition (mean, median, range)
- [ ] Number of biological and technical replicates
- [ ] Timepoint(s) post-transduction
- [ ] Selection markers and sort strategy

**Data Quality:**
- [ ] Sequencing depth (reads per cell, genes per cell, UMI per cell)
- [ ] Doublet rate (estimated or measured)
- [ ] Guide assignment accuracy (% cells with detected guide)
- [ ] Batch effects (gem group, lane, sort date)
- [ ] Quality control thresholds (min genes, max mitochondrial %)

**Analysis Methods:**
- [ ] Normalization approach (with justification)
- [ ] Differential expression test (statistical method, FDR correction)
- [ ] Dimensionality reduction (PCA components, UMAP parameters)
- [ ] Batch correction (if applicable)
- [ ] GI model specification (linear, nonlinear, etc.)

**Validation:**
- [ ] Positive controls (expected hits detected?)
- [ ] Negative controls (null distribution appropriate?)
- [ ] Orthogonal validation (which hits, which method)
- [ ] Reproducibility across replicates (correlation values)

**Data Availability:**
- [ ] Raw sequencing data (GEO, SRA accession)
- [ ] Processed count matrices
- [ ] Metadata (cell annotations, perturbation identities)
- [ ] Analysis code (GitHub, Zenodo)

### 5.8.2 Recommended Visualizations

**Figure 1: Experimental Overview**
- Library design schematic
- Cell numbers per condition (bar plot)
- UMAP colored by perturbation or cell cycle phase

**Figure 2: Quality Control**
- Genes vs. UMI per cell (scatter)
- Doublet detection (if applicable)
- Guide detection rate per cell
- Batch effect assessment (PCA colored by gem group)

**Figure 3: Differential Expression Summary**
- Volcano plots for key perturbations
- Heatmap of top DE genes across conditions
- Pathway enrichment (dot plot)

**Figure 4: Genetic Interactions**
- GI matrix (heatmap of residuals)
- Linear model fit for example pairs (scatter)
- Prediction accuracy (correlation plot)

**Figure 5: Validation**
- Comparison to orthogonal method (scatter: Perturb-seq vs. bulk)
- Known pathway members recovered (bar chart)
- Functional validation (flow cytometry, Western blot)

---

## 5.9 Summary: Framework Application

### 5.9.1 Using This Framework

**For Experimentalists:**
1. Use **Section 5.4 (Decision Tree)** to select appropriate method before starting
2. Consult **Section 5.3.2 (Comparison Table)** to understand trade-offs
3. Follow **Section 5.8 (Reporting Standards)** to ensure reproducibility
4. Plan **Section 5.6.2 (Validation Hierarchy)** into budget and timeline

**For Computational Biologists:**
1. Apply **Section 5.5 (Benchmarking)** to assess new analysis methods
2. Use **Section 5.3.1 (Metrics Table)** as target performance benchmarks
3. Compare to **Section 5.7 (Method Evolution)** to stay current with field

**For Method Developers:**
1. Evaluate new approaches against **Section 5.2 (Evaluation Criteria)**
2. Establish performance using **Section 5.5.1 (Test Cases)**
3. Position in landscape via **Section 5.3.2 (Method Comparison)**

**For Reviewers/Evaluators:**
1. Check studies against **Section 5.8.1 (Minimum Information Checklist)**
2. Assess claims using **Section 5.2 (Standardized Criteria)**
3. Verify validation via **Section 5.6.2 (Validation Hierarchy)**

### 5.9.2 Key Takeaways

1. **No Universal Best Method**: Optimal approach depends on research question, budget, and cell type
2. **Norman et al. Excels at Mechanism**: Best for pathway dissection and GI mapping with rich phenotypes
3. **Validation is Critical**: Computational predictions must be orthogonally confirmed
4. **Field is Rapidly Evolving**: Methods from 2019 are foundation, but newer techniques offer advantages
5. **Standardization Needed**: Consistent reporting enables fair cross-study comparison

---

**End of Section 5: Comparison Framework**
