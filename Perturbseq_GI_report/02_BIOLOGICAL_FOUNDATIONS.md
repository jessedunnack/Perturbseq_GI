# Biological Foundations - Norman et al. Perturb-seq GI Approach

**Report Section:** 2 of 7
**Focus:** Biological theory, experimental rationale, and cellular context

---

## Table of Contents

1. [Genetic Interactions: Theory and Biology](#genetic-interactions-theory-and-biology)
2. [K562 Cell System](#k562-cell-system)
3. [CRISPRa Mechanism](#crispra-mechanism)
4. [Hematopoietic Biology](#hematopoietic-biology)
5. [Gene Selection and Rationale](#gene-selection-and-rationale)
6. [Perturbation Biology](#perturbation-biology)
7. [Single-Cell Heterogeneity](#single-cell-heterogeneity)

---

## Genetic Interactions: Theory and Biology

### What Are Genetic Interactions?

**Definition:** A genetic interaction (GI) occurs when the phenotypic effect of one gene depends on the state of another gene.

**Mathematical Formulation:**
- **Additive (no interaction):** Φ_AB = Φ_A + Φ_B
- **Interaction:** Φ_AB ≠ Φ_A + Φ_B
- **Interaction score:** ε = Φ_AB - (Φ_A + Φ_B)

Where Φ represents the phenotypic effect.

### Types of Genetic Interactions

#### 1. **Negative Genetic Interactions (Aggravating)**

**Synthetic Lethality:**
- Individual mutations viable
- Combined mutations lethal
- **Example:** DNA repair pathways (BRCA1/2 + PARP)
- **Biology:** Loss of redundant or parallel pathways

**Synthetic Sick/Slow:**
- Combined effect worse than additive
- Reduced fitness but not lethal
- **Example:** Parallel metabolic pathways

#### 2. **Positive Genetic Interactions (Alleviating)**

**Suppression:**
- One mutation suppresses phenotype of another
- **Example:** Downstream epistasis (kinase-substrate)
- **Biology:** Compensatory mechanisms

**Epistasis:**
- One mutation masks effect of another
- **Example:** Linear pathway (A → B → C)
- **Biology:** Downstream components dominate phenotype

#### 3. **Synergistic Interactions**

**Amplifying:**
- Combined effect greater than additive
- **Example:** Co-activators of transcription
- **Biology:** Cooperative or complementary functions

### Why GIs Matter Biologically

1. **Pathway Architecture**
   - Reveal functional relationships
   - Identify pathway components
   - Determine regulatory logic

2. **Robustness and Redundancy**
   - Parallel pathways (synthetic lethality)
   - Feedback compensation (suppression)
   - Modular organization

3. **Disease Mechanisms**
   - Genetic modifiers (disease severity)
   - Compensatory mutations (drug resistance)
   - Synthetic lethal vulnerabilities (cancer therapy)

4. **Evolution**
   - Epistasis shapes adaptive landscapes
   - Constrains evolutionary trajectories
   - Creates phenotypic complexity

### Traditional GI Detection

**Classical Methods:**
- Yeast Synthetic Genetic Array (SGA)
- E-MAP (Epistatic MiniArray Profile)
- Measured by: growth rate, colony size, viability

**Limitations:**
- Single phenotype (typically fitness)
- Misses mechanistic details
- Cannot distinguish interaction types with complex phenotypes

### Transcriptional GIs: Conceptual Advance

**Key Insight:** Phenotype is not scalar but high-dimensional

**Advantages:**
1. **Mechanistic Resolution:** See which genes/pathways change
2. **Functional Classification:** Distinguish interaction types
3. **Heterogeneity:** Single-cell resolution reveals subpopulations
4. **Prediction:** Transcriptional similarity enables prediction

---

## K562 Cell System

### Cell Line Origin and Characteristics

**Background:**
- Isolated in 1970 from chronic myelogenous leukemia (CML) patient
- Derived from bone marrow during blast crisis
- BCR-ABL fusion positive (Philadelphia chromosome)

**Karyotype:**
- Near-triploid (66 chromosomes)
- Multiple structural rearrangements
- Chromosomally unstable

**Lineage Potential:**
- Erythroid differentiation (hemoglobin production)
- Megakaryocytic differentiation (platelet precursors)
- Granulocytic differentiation (myeloid lineage)
- **Multilineage capacity makes it ideal for differentiation studies**

### Why K562 for GI Studies?

**Advantages:**
1. **Multilineage Capacity**
   - Can differentiate to multiple blood cell types
   - Rich phenotypic space to explore
   - Relevant to hematopoietic biology

2. **Established Model**
   - Well-characterized transcriptome
   - Extensive prior studies (baseline knowledge)
   - Validated differentiation protocols

3. **Fast Growth**
   - Short doubling time (~20 hours)
   - Suspension culture (easy handling)
   - Amenable to pooled screens

4. **CRISPRa Compatibility**
   - Stably transfected with SunTag system
   - Efficient transcriptional activation
   - Consistent perturbation effects

**Limitations:**
1. **Cancer-Derived**
   - Abnormal karyotype
   - Dysregulated pathways
   - May not represent normal cells

2. **Cell Line Artifacts**
   - Adaptation to culture
   - Clonal selection
   - Epigenetic drift

3. **Context-Specific**
   - Results may not generalize
   - Hematopoietic-focused
   - Limited to accessible chromatin

### Hematopoietic Differentiation Context

**Normal Hematopoiesis:**
```
HSC (Hematopoietic Stem Cell)
├── Myeloid Progenitor
│   ├── Erythrocyte (red blood cells)
│   ├── Megakaryocyte (platelets)
│   └── Granulocyte (neutrophils, etc.)
└── Lymphoid Progenitor
    ├── T cells
    └── B cells
```

**K562 Position:**
- Myeloid lineage
- Can differentiate to erythroid, megakaryocytic, or granulocytic
- Blocked at progenitor stage (CML characteristic)

**Differentiation Markers:**
- **Erythroid:** Hemoglobins (HBB, HBG), CD235a (glycophorin A), GATA1
- **Megakaryocytic:** CD61, CD41, GATA1, FLI1
- **Granulocytic:** CD11b, CD14, MPO

---

## CRISPRa Mechanism

### SunTag System Architecture

**Components:**
1. **dCas9-SunTag Fusion**
   - Catalytically dead Cas9 (DNA binding only)
   - SunTag: 10× GCN4 peptide repeats

2. **scFv-VP64-p65-Rta Activation Complex**
   - scFv: single-chain antibody (binds GCN4)
   - VP64: transcriptional activation domain (4× VP16)
   - p65: NF-κB transactivation domain
   - Rta: EBV trans-activator

3. **sgRNA**
   - Guides dCas9 to target promoter/enhancer
   - Recruits activation complex

**Mechanism:**
```
sgRNA → dCas9 binds DNA → SunTag recruits scFv-VP64-p65-Rta →
Transcriptional activation → Increased mRNA → Gain-of-function
```

### Advantages of CRISPRa

1. **Reversible**
   - No permanent genetic changes
   - Transient perturbation

2. **Tunable**
   - Activation strength depends on:
     - sgRNA efficiency
     - Proximity to TSS
     - Chromatin accessibility

3. **Multiplexable**
   - Multiple sgRNAs per cell (double perturbations)
   - Pooled library screens

4. **Physiological Direction**
   - Gain-of-function complements CRISPRi/KO
   - Mimics gene duplication/activation

### CRISPRa Limitations

1. **Non-Physiological Levels**
   - Overexpression may exceed normal range
   - Stoichiometry imbalances
   - Neomorphic effects possible

2. **Chromatin Dependency**
   - Closed chromatin: weak activation
   - Enhancer context matters
   - Cell-type specific

3. **Off-Target Effects**
   - sgRNA mismatch tolerance
   - Nearby gene activation
   - Spurious binding sites

4. **Indirect Effects**
   - Feedback regulation
   - Downstream consequences
   - Difficult to attribute causality

### Gene Activation Validation

**From Norman et al. 2019:**
- Target gene activation levels varied broadly
- Minimal correlation with DE gene count (R = 0.07)
- **Interpretation:** Even small increases in some genes strongly alter state

**Quality Control:**
- Median target activation: ~2-5 fold
- Range: 1.5× to >10×
- Validated by qPCR for key genes

---

## Hematopoietic Biology

### Erythroid Differentiation

**Process:**
1. **Commitment:** Erythroid transcription factors (GATA1, KLF1)
2. **Maturation:** Hemoglobin synthesis, enucleation
3. **Markers:** HBB, HBG, CD235a, SLC25A37 (iron import)

**Regulation:**
- EPO (erythropoietin) signaling
- Iron availability
- Hypoxia response

**CBL-CNN1 Finding:**
- Unexpected synergy inducing erythroid differentiation
- 6-39× hemoglobin induction
- Validated in HUDEP2 cells (erythroid progenitors)
- **Biological significance:** Novel differentiation pathway

### Granulocytic Differentiation

**Process:**
1. **Commitment:** Myeloid transcription factors (C/EBPα, PU.1)
2. **Maturation:** Granule formation, neutrophil/monocyte morphology
3. **Markers:** CD11b, CD14, MPO (myeloperoxidase)

**Regulation:**
- G-CSF (granulocyte colony-stimulating factor)
- C/EBP family
- Inflammatory signals

**GI Findings:**
- Distinct cluster in manifold
- Separate from erythroid/megakaryocytic

### Megakaryocytic Differentiation

**Process:**
1. **Commitment:** Megakaryocyte transcription factors (GATA1, FLI1)
2. **Maturation:** Polyploidization, platelet release
3. **Markers:** CD41, CD61, GATA1

**Regulation:**
- TPO (thrombopoietin) signaling
- Ploidy control
- Cytoskeletal rearrangement

**GI Findings:**
- Megakaryocytic "priming" cluster
- Overlaps partially with erythroid (GATA1 shared)

### Cell Cycle Regulation

**Phases:**
- **G1:** Growth, pre-replication checkpoint
- **S:** DNA synthesis
- **G2:** Growth, pre-mitosis checkpoint
- **M:** Mitosis

**GI Context:**
- Cell cycle arrest is common GI phenotype
- Must be regressed out to see other phenotypes
- **Cell cycle scoring:** 167 marker genes (Norman approach)

**Markers Used:**
- G1-S: CDC6, GMNN, MCM5, PCNA (17 genes)
- S: ASF1B, CDCA5, DHFR, TYMS (23 genes)
- G2-M: AURKB, CCNA2, CDK1 (35 genes)
- M: AURKA, BIRC5, CENPA, MKI67, PLK1 (60 genes)
- M-G1: AMD1, CDC42, PRC1 (32 genes)

---

## Gene Selection and Rationale

### Initial Fitness Screen

**Approach:**
- Dual sgRNA library: 28,680 unique pairs
- Selection over 10 days
- GI scores from deviation of observed vs. expected fitness

**Selection Criteria:**
- 112 "hit" genes chosen
- Enhancers or inhibitors of K562 growth
- Biased toward cell cycle/differentiation regulators

### Gene Categories

#### 1. **Transcription Factors (TFs)**
- **Examples:** ETS2, GATA1, FLI1, CEBPA
- **Role:** Master regulators of cell state
- **Rationale:** Drive differentiation, alter expression programs

#### 2. **Kinases**
- **Examples:** MAPK1, CDK1, AURKB
- **Role:** Signal transduction, phosphorylation cascades
- **Rationale:** Key regulatory nodes, druggable

#### 3. **Phosphatases**
- **Examples:** DUSP9
- **Role:** Dephosphorylation, oppose kinases
- **Rationale:** Balance signaling, reveal pathway logic

#### 4. **Cell Cycle Regulators**
- **Examples:** CDC6, PLK1, BIRC5
- **Role:** Cell division control
- **Rationale:** Common GI phenotype (arrest)

#### 5. **Chromatin Modifiers**
- **Examples:** (subset in 112 genes)
- **Role:** Epigenetic regulation
- **Rationale:** Alter transcriptional accessibility

#### 6. **Ubiquitin Ligases**
- **Examples:** CBL
- **Role:** Protein degradation
- **Rationale:** Regulate protein stability, signaling

#### 7. **Cytoskeletal/Structural**
- **Examples:** CNN1 (calponin)
- **Role:** Cell shape, contractility
- **Rationale:** Differentiation-associated

### Gene Pairing Logic

**Selection for Perturb-seq:**
- 132 gene pairs from fitness GI map
- Selected for:
  - Strong GI scores (positive or negative)
  - Diversity of interaction types
  - Known or hypothesized functional relationships

**Coverage:**
- All 112 singles
- 132 pairs (selected subset of 28,680 tested in fitness)
- **Total:** 287 conditions

---

## Perturbation Biology

### Gain-of-Function Effects

**Transcription Factors:**
- Activate target genes
- Induce differentiation programs
- Can reprogram cell state
- **Example:** GATA1 → erythroid genes

**Kinases:**
- Activate signaling cascades
- Phosphorylate substrates
- Alter protein function
- **Example:** MAPK1 → ETS2 activation

**Opposing Regulators:**
- Phosphatases antagonize kinases
- E3 ligases promote degradation
- Competitive interactions
- **Example:** DUSP9 inhibits MAPK1

### Double Perturbation Effects

**Additive:**
- Independent pathways
- Effects sum
- No interaction

**Epistatic:**
- One pathway downstream of other
- Downstream dominates phenotype
- Asymmetric coefficients
- **Example:** DUSP9/MAPK1/ETS2 pathway

**Synergistic:**
- Cooperativity
- Amplified effects
- Both coefficients > 1
- **Example:** CBL + CNN1 → erythroid

**Suppressive:**
- Mutual antagonism
- Attenuated effects
- Both coefficients < 1
- **Example:** Opposing differentiation programs

### Dose-Response Considerations

**Variable Activation:**
- sgRNA efficiency varies
- Chromatin context matters
- Cell-to-cell variability

**Implications:**
- Some cells highly activated, others weakly
- Population heterogeneity
- Principal curve analysis captures continuum

---

## Single-Cell Heterogeneity

### Sources of Variability

#### 1. **Technical**
- sgRNA delivery efficiency (MOI variability)
- Activation strength variation
- Sequencing depth differences

#### 2. **Biological**
- Cell cycle stage
- Stochastic gene expression
- Epigenetic state
- Differentiation stage

#### 3. **Historical**
- Time since perturbation
- Transient dynamics
- Memory of prior state

### Heterogeneity as Signal

**Advantages:**
1. **Reveals Dynamics**
   - Cells at different stages of response
   - Trajectory inference possible
   - Mechanistic insights

2. **Identifies Subpopulations**
   - Distinct response modes
   - Bifurcations in cell fate
   - Rare cell states

3. **Tests Robustness**
   - Consistent vs. variable responses
   - Penetrance of phenotype
   - Stochastic vs. deterministic

**Example from Norman et al.:**
- DUSP9/MAPK1 double perturbation
- Principal curve analysis
- Distinct gene sensitivity classes
- Antagonistic dynamics within population

### Cell Cycle Confounding

**Problem:**
- Cell cycle stage dominates transcriptional variation
- Obscures perturbation-specific effects

**Solution:**
1. **Score cells** for cell cycle phase (167 marker genes)
2. **Regress out** cell cycle scores from expression
3. **Analyze residuals** for perturbation effects

**Validation:**
- Cell cycle regression improves clustering
- Perturbation effects clearer
- Still captures cell cycle arrest phenotypes (when intended)

---

## Biological Assumptions and Limitations

### Assumptions

1. **Transcriptome Reflects Phenotype**
   - Assumption: mRNA levels indicate cell state
   - Reality: Protein levels, PTMs, localization also matter
   - **Validity:** Generally true for cell identity/differentiation

2. **Gain-of-Function Is Informative**
   - Assumption: Overexpression reveals function
   - Reality: May be non-physiological, stoichiometry issues
   - **Validity:** Complements LOF, discovers activating functions

3. **K562 Generalizes**
   - Assumption: GIs in K562 occur in other contexts
   - Reality: Cell-type and genetic background specific
   - **Validity:** Hematopoietic-relevant, but limited

4. **Population Average Represents Perturbation**
   - Assumption: Mean expression captures effect
   - Reality: Heterogeneity may be important
   - **Validity:** Justified by single-cell analysis, but averages used for efficiency

### Biological Limitations

1. **Context Dependency**
   - GIs vary by cell type, genetic background, environment
   - K562 results may not generalize

2. **Incomplete Phenotype**
   - Transcriptome is one modality
   - Missing: proteome, metabolome, morphology

3. **Endpoint Measurement**
   - Snapshot after perturbation
   - Missing: dynamics, temporal order

4. **Positive Selection Only**
   - 112 genes chosen for growth effects
   - Missing: neutral interactions, non-growth phenotypes

---

## Key Biological Insights from Study

### 1. Fitness Collapses Phenotypic Diversity

**Finding:** Multiple phenotypically distinct GIs have similar fitness

**Example:**
- Cell cycle arrest (G1, S, G2-M) → all reduce growth
- Differentiation (erythroid, granulocytic) → both reduce growth
- **Manifold reveals:** These are different cellular states

**Implication:** Scalar fitness measurements miss functional information

### 2. Unexpected Synergies Exist

**Finding:** CBL + CNN1 synergistically induce erythroid differentiation

**Context:**
- CBL: E3 ubiquitin ligase (signal regulation)
- CNN1: Calponin (smooth muscle, cytoskeletal)
- No prior connection expected

**Mechanism (hypothesized):**
- CBL regulates receptor tyrosine kinases (RTKs)
- CNN1 alters cytoskeletal dynamics
- Convergent pathways activate GATA1/erythroid program

**Implication:** Discovery-oriented screens find novel biology

### 3. Linear Pathways Reconstructable

**Finding:** DUSP9 → MAPK1 → ETS2 pathway inferred from GI coefficients

**Method:**
- Asymmetric coefficients in pairwise models
- Downstream perturbations dominate phenotype (epistasis)

**Validation:**
- Consistent with known biochemistry
- DUSP9 is MAPK phosphatase
- MAPK1 activates ETS2 TF

**Implication:** Pathway order determined without prior knowledge

### 4. Single-Cell Dynamics Reveal Mechanisms

**Finding:** DUSP9/MAPK1 cells show antagonistic gene classes

**Observation:**
- Some genes track with DUSP9 effect
- Others track with MAPK1 effect
- Population heterogeneity along principal curve

**Interpretation:**
- Historical differences (time since perturbation)
- OR stochastic gene expression
- Reveals opposing regulatory forces

**Implication:** Bulk measurements miss population structure

---

## Biological Validation

### In-Study Validation

1. **Differential Expression**
   - Kolmogorov-Smirnov test (α = 0.001)
   - Robust to distributional assumptions
   - Validated on known marker genes

2. **Cell Cycle Markers**
   - 167 curated genes
   - Refined for co-expression (threshold = 0.3)
   - Consistent phase assignment

3. **Pathway Consistency**
   - Known regulators cluster together
   - Pathway members co-occur
   - Upstream/downstream relationships match literature

### External Validation

1. **HUDEP2 Cells**
   - CBL + CNN1 tested in erythroid progenitor line
   - Confirmed differentiation phenotype
   - Validates K562 finding in relevant context

2. **Literature Concordance**
   - DUSP9-MAPK1-ETS2 pathway known
   - GATA1 as erythroid master regulator confirmed
   - Cell cycle markers from prior studies

3. **Fitness Map Consistency**
   - Perturb-seq GIs correlate with fitness GIs
   - Validates transcriptional approach
   - Adds mechanistic layer

---

## Biological Significance for the Field

### Advances for Genetic Interaction Biology

1. **Mechanistic GI Classification**
   - Moves beyond binary (synthetic lethal/suppressor)
   - Quantitative, continuous scale
   - Functionally interpretable

2. **Single-Cell Resolution**
   - Reveals heterogeneity in responses
   - Enables trajectory analysis
   - Captures population dynamics

3. **Predictive Framework**
   - Transcriptional similarity enables prediction
   - Reduces experimental burden
   - Scales to genome-wide

### Advances for Hematopoietic Biology

1. **Differentiation Regulators**
   - CBL-CNN1 as erythroid activators
   - Validates multilineage capacity of K562
   - New targets for erythroid disorders

2. **Pathway Characterization**
   - DUSP9-MAPK1-ETS2 confirmed in K562
   - Relevant to leukemia biology
   - Potential therapeutic targets

3. **Cell Cycle Integration**
   - Cell cycle regression enables clean differentiation analysis
   - Validates marker-based scoring
   - Applicable to other hematopoietic screens

---

## Summary: Biological Foundations

**Core Biology:**
- Genetic interactions reveal pathway logic and functional relationships
- K562 multilineage hematopoietic system enables differentiation studies
- CRISPRa gain-of-function complements loss-of-function approaches
- Single-cell resolution captures heterogeneity and dynamics

**Key Insights:**
- Fitness collapses phenotypic diversity (manifold reveals complexity)
- Unexpected synergies discoverable (CBL-CNN1 → erythroid)
- Linear pathways reconstructable (DUSP9→MAPK1→ETS2)
- Population heterogeneity is informative (antagonistic dynamics)

**Biological Validity:**
- Validated in HUDEP2 cells (erythroid progenitors)
- Consistent with literature (pathway knowledge)
- Robust statistical methods (KS test, cell cycle regression)

**Limitations:**
- K562 is cancer cell line (may not generalize)
- CRISPRa is non-physiological (overexpression artifacts)
- Transcriptome incomplete (protein/metabolome missing)
- Context-dependent (hematopoietic focus)

---

**Report Section:** 2 of 7
**Next:** 03_MATHEMATICAL_STATISTICAL_METHODS.md
