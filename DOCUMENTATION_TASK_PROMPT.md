# Comprehensive Documentation Task: Perturbseq Python Library
## Systematic Analysis Following Proven Methodology

**Repository:** Perturbseq_GI (Norman et al. Science 2019)
**Target:** Python library in `perturbseq/` subdirectory
**Date:** 2025-11-08
**Branch:** claude/r-package-documentation-methodology-011CUvqpDuh6j2ufexBTSTve
**Methodology:** 6-phase systematic documentation approach (proven on Mixscale R package)

---

## Executive Summary

**Objective:** Create comprehensive, verified technical documentation for the `perturbseq` Python library following the systematic methodology that achieved 100% accuracy on Mixscale.

**Scope:**
- Python library for loading and manipulating Perturb-seq experiments
- Located in `/home/user/Perturbseq_GI/perturbseq/`
- Initial file inventory: 7 Python modules (~156K total bytes)
- Associated with Norman et al. Science 2019 publication

**Expected Deliverables:**
1. Comprehensive technical documentation (module-by-module)
2. Function/class inventory with full specifications
3. Algorithm descriptions with code verification
4. Workflow examples and cross-references
5. Comprehensive audit report with certification
6. Supplemental documentation for any undocumented components

---

## Phase 0: Initial Discovery & Context Gathering

### Tasks

#### 0.1 Read Core Package Files

**Execute:**
```bash
# Primary files to read
- README.md (DONE - read during initial discovery)
- perturbseq/__init__.py
- perturbseq/LICENSE.txt (optional - for attribution)

# Get overview of Norman et al. Science 2019 paper context
# (Available from README references)
```

**Questions to Answer:**
- What does the perturbseq library do? (biological/analytical purpose)
- What are the core capabilities?
- What is exported from __init__.py? (public API)
- What are the dependencies?
- How does it integrate with the analysis notebooks?

#### 0.2 Identify Documentation Resources

**Check for:**

1. ✅ **Publication:** Norman et al. Science 2019
   - DOI: Check README for exact citation
   - Methods section will contain algorithm details
   - Figures show expected outputs

2. **Tutorial:** Referenced in README
   - `perturbseq_demo` repository mentioned
   - Self-contained tutorial available
   - Provides usage patterns

3. **Existing Documentation:**
   - Python docstrings in source files
   - Comments and inline documentation
   - Type hints (if any)

4. **Examples/Tests:**
   - Analysis notebooks in parent directory (GI_*.ipynb)
   - Real usage patterns from publication
   - Expected input/output formats

**Action Items:**
- [ ] Read perturbseq/__init__.py to identify public API
- [ ] Check for existing docstrings in each module
- [ ] Review at least 1-2 analysis notebooks to understand usage patterns
- [ ] Note if perturbseq_demo repository is accessible

#### 0.3 Map File Structure

**Execute:**
```bash
ls -lh perturbseq/*.py
wc -l perturbseq/*.py
```

**Expected Files (from initial scan):**
```
perturbseq/
├── __init__.py              (? lines)   - Public API exports
├── cell_population.py       (? lines)   - Core data structure
├── differential_expression.py (? lines) - Statistical analysis
├── expression_normalization.py (? lines) - Data preprocessing
├── cell_cycle.py            (? lines)   - Cell cycle analysis
├── transformers.py          (? lines)   - Data transformations
├── util.py                  (? lines)   - Utility functions
└── LICENSE.txt              (? lines)   - Apache 2.0 license
```

**Deliverable:** Complete inventory with:
- Exact line counts
- Preliminary purpose assessment
- Identification of main classes vs helper functions
- Dependency relationships

---

## Phase 1: Systematic Code Reading & Initial Documentation

### Module Structure (Preliminary)

Based on filenames and README context, organize documentation by functional modules:

**Module 1: Core Data Structures**
- cell_population.py
- Primary classes for representing Perturb-seq experiments

**Module 2: Data Loading & Preprocessing**
- expression_normalization.py
- Loading 10X Cellranger outputs
- Normalization methods

**Module 3: Statistical Analysis**
- differential_expression.py
- DE testing methods
- Statistical utilities

**Module 4: Specialized Analysis**
- cell_cycle.py
- Cell cycle scoring and regression

**Module 5: Data Transformations**
- transformers.py
- Data manipulation utilities

**Module 6: Utilities**
- util.py
- Helper functions

**Module 7: Public API & Integration**
- __init__.py
- Exported interface
- Integration with notebooks

### Documentation Template (Adapted for Python)

**For each function/class:**

```markdown
### Function/Class: name()

#### Classification
- Module: [module_name.py]
- Export Status: [PUBLIC (in __init__.py) / INTERNAL]
- Type: [Function / Class / Method]
- File Location: [file:line]

#### Purpose
[1-2 sentence description]

#### When to Use
[Bulleted list of use cases]

#### Algorithm (for functions)
[Step-by-step breakdown]
[Mathematical formulas if applicable]

#### Class Structure (for classes)
- Attributes: [list with types]
- Methods: [list with brief descriptions]
- Inheritance: [parent classes if any]

#### Function/Method Signature
```python
def function_name(
    param1: type = default1,    # Description
    param2: type = default2,    # Description
    ...
) -> return_type:
```

#### Parameters
- **param1** (type): Description
  - Default: value
  - Constraints: [if any]

#### Return Value
[Type and structure]

#### Usage Examples
```python
# Example 1: Basic usage
result = function_name(...)

# Example 2: Advanced usage from notebooks
...
```

#### Code Reference
- Implementation: [file:line-range]
- Called by: [other functions]
- Calls: [dependencies]
- Used in notebooks: [which GI_*.ipynb files]
```

### Systematic Reading Process

**For each file:**

1. **Read entire file** using Read tool
2. **Identify all classes and functions:**
   ```bash
   grep -n "^class\|^def " perturbseq/[file].py
   ```

3. **Classify components:**
   - Classes vs functions
   - Public API (exported) vs internal
   - Core vs helper

4. **Document each component** using template above

5. **Extract algorithms** from implementation
   - Read code line-by-line for complex methods
   - Identify mathematical operations
   - Cross-reference with Norman et al. paper

6. **Work incrementally** - Report progress after each module

---

## Phase 2: Cross-References & Integration Documentation

### Tasks

#### 2.1 Workflow Diagrams

**Create flowcharts showing:**

1. **Typical analysis pipeline** (based on notebooks)
```
Example from GI_generate_populations.ipynb:
Load data → Normalize → Filter → Annotate perturbations → Save
```

2. **Data flow** through class structures
```
CellRanger output → CellPopulation → Normalized expression → DE results
```

3. **Dependencies** (imports and function calls)

#### 2.2 Cross-Reference Tables

**Create tables:**

**Classes → Files:**
| Class | File | Lines | Export Status | Purpose |
|-------|------|-------|---------------|---------|
| CellPopulation | cell_population.py | ? | PUBLIC | Main data structure |
| ... | ... | ... | ... | ... |

**Functions → Notebooks:**
| Function | Used In Notebooks | Purpose |
|----------|------------------|---------|
| load_cellranger_data | GI_generate_populations | Data loading |
| ... | ... | ... |

**Methods → Publication:**
| Method | Science 2019 Reference | Purpose |
|--------|----------------------|---------|
| normalize_expression | Methods: "Normalization" | Library size normalization |
| ... | ... | ... |

#### 2.3 End-to-End Examples

**Provide complete working examples:**

1. **Minimal example** - Load and process basic experiment
2. **Realistic analysis** - Reproduce key steps from GI notebooks
3. **Advanced workflow** - Multi-step analysis pipeline

Include:
- Import statements
- Data loading
- Preprocessing steps
- Analysis calls
- Expected output structure

---

## Phase 3: Comprehensive Audit & Verification

### Tasks

#### 3.1 File Coverage Verification

**Execute:**
```bash
ls perturbseq/*.py
# Verify all .py files documented (excluding LICENSE.txt)
```

**Deliverable:** Confirmation that 100% of source files examined

#### 3.2 Component Inventory

**Extract all classes and functions:**
```bash
# Find all class definitions
grep -n "^class " perturbseq/*.py

# Find all function definitions
grep -n "^def " perturbseq/*.py

# Check __init__.py exports
grep -n "from\|import" perturbseq/__init__.py
```

**Create inventory:**
1. Total classes: [N]
2. Total functions (module-level): [M]
3. Total methods (in classes): [K]
4. Public API (exported in __init__.py): [P]
5. Internal components: [N+M+K-P]
6. Components with docstrings: [X]
7. **GAP ANALYSIS:** [N+M+K-X] undocumented components

**Deliverable:** Complete inventory table

#### 3.3 Algorithm Cross-Check

**For each core function/method:**

1. **Read actual implementation** (specific line ranges)
2. **Compare documented algorithm to code** line-by-line
3. **Verify mathematical operations** match description
4. **Check for discrepancies**

**Verification Template:**
```markdown
### Verification: [function/method_name]

**Documented Algorithm:**
[What documentation says]

**Actual Code (file:lines):**
```python
[Actual code snippet]
```

**Status:** ✅ MATCH / ❌ DISCREPANCY

**Notes:** [Any differences]
```

**Target:** 100% algorithmic accuracy

#### 3.4 Parameter Specification Verification

**For each documented function/method:**

1. **Read function signature** from source
2. **Extract parameter names, types, defaults**
3. **Compare to documented parameters**
4. **Check:**
   - All parameters documented? ✓
   - Correct default values? ✓
   - Accurate type annotations? ✓
   - Descriptions match behavior? ✓

**Create verification table:**

| Parameter | Documented Type | Code Type | Documented Default | Code Default | Match? |
|-----------|----------------|-----------|-------------------|--------------|--------|
| ... | ... | ... | ... | ... | ✅/❌ |

**Target:** 100% parameter accuracy

#### 3.5 Publication Concordance Check

**Read Norman et al. Science 2019:**

1. **Methods section** - Extract algorithmic descriptions
2. **Compare to code implementation**
3. **Verify documentation matches both code AND paper**

**Check for:**
- Normalization methods described in paper
- Statistical tests used
- Data filtering criteria
- Any custom algorithms

**Target:** 100% concordance

---

## Phase 4: Gap Filling & Supplemental Documentation

### Tasks

#### 4.1 Prioritize Missing Components

**Classify by importance:**

**Priority 1 - CRITICAL:**
- Classes/functions in public API (__init__.py) without documentation
- Core analytical functions
- Components with no docstrings at all

**Priority 2 - HIGH:**
- Important methods in main classes
- Internal helpers called by multiple functions
- Statistical/algorithmic functions

**Priority 3 - MEDIUM:**
- Simple utility functions
- Wrapper functions
- Deprecated functions (if any)

#### 4.2 Document Missing Components

**For each gap identified:**
1. Read implementation carefully
2. Understand purpose and usage
3. Document using full template
4. Include code references
5. Add usage examples from notebooks if available

**Output:** PERTURBSEQ_DOCUMENTATION_SUPPLEMENT.md

#### 4.3 Document Internal Helpers

**Even if not exported, document:**
- Purpose (why does this exist?)
- Algorithm (what does it do?)
- Usage context (which functions call it?)
- Examples (if non-trivial)

---

## Phase 5: Audit Report & Certification

### Tasks

#### 5.1 Create Audit Report

**Structure:**

```markdown
# Perturbseq Library Documentation - Comprehensive Audit Report

## Executive Summary
- Audit outcome: PASS/FAIL
- Key metrics
- Summary of findings

## Audit Methodology
- Phase 0: Context gathering
- Phase 1: Systematic documentation (7 modules)
- Phase 2: Integration analysis
- Phase 3: Verification (files, components, algorithms, parameters)
- Phase 4: Gap filling
- Phase 5: Certification

## Findings
- Files examined: X/7
- Classes documented: X/Y
- Functions documented: X/Y
- Methods documented: X/Y
- Missing components discovered: N
- Errors found: M
- Discrepancies: K

## Verification Summary by Module
[For each module:]
- Components documented: X/Y
- Algorithm accuracy: %
- Parameter accuracy: %
- Docstring coverage: %
- Status: ✅/⚠️/❌

## Manuscript Concordance
- Methods from Norman et al. verified: X/Y
- Algorithms matching publication: %
- Status: ✅/⚠️

## Recommendations
1. Priority 1 items
2. Priority 2 items
3. Future improvements

## Audit Certification
I certify that:
✅ All Python source files examined
✅ All classes and functions inventoried
✅ Algorithms verified against code
✅ Parameters cross-checked
✅ Public API fully documented
✅ Integration with notebooks verified
✅ Publication concordance checked

**Auditor:** Claude (Sonnet 4.5)
**Date:** 2025-11-08
**Repository:** Perturbseq_GI
**Commit:** [Git hash]
```

#### 5.2 Metrics Dashboard

| Metric | Value |
|--------|-------|
| Total Python files | 7 |
| Total classes | N |
| Total functions | M |
| Total methods | K |
| Public API components | P |
| Documentation coverage | X% |
| Algorithmic accuracy | Y% |
| Parameter accuracy | Z% |
| Code lines audited | L |
| Notebook integration verified | Q/12 |

#### 5.3 Completion Checklist

```markdown
## Verification Checklist

### File Coverage
- [ ] All .py files in perturbseq/ examined
- [ ] __init__.py exports documented
- [ ] README.md cross-referenced

### Component Documentation
- [ ] All exported classes documented
- [ ] All exported functions documented
- [ ] All public methods documented
- [ ] Key internal helpers documented
- [ ] Algorithm descriptions complete
- [ ] Parameter specs complete

### Accuracy Verification
- [ ] Function signatures verified
- [ ] Algorithms cross-checked
- [ ] Parameters validated
- [ ] Type hints documented

### Publication Integration
- [ ] Norman et al. Methods cross-referenced
- [ ] Algorithms verified against paper
- [ ] Citations included

### Notebook Integration
- [ ] Usage patterns from GI_*.ipynb analyzed
- [ ] Examples match actual usage
- [ ] Data flow verified

### Deliverables
- [ ] Main documentation complete
- [ ] Audit report created
- [ ] Supplemental documentation (if needed)
- [ ] All committed to git
- [ ] All pushed to remote
```

---

## Phase 6: Deliverables & Handoff

### Final Outputs

#### 6.1 Documentation Files

**Primary Documentation:**
```
PERTURBSEQ_LIBRARY_DOCUMENTATION.md
- Comprehensive technical documentation
- Organized by 7 modules
- Class/function/method breakdown
- Algorithm descriptions
- Usage examples from notebooks
- Cross-reference tables
```

**Audit Report:**
```
PERTURBSEQ_DOCUMENTATION_AUDIT_REPORT.md
- Verification methodology
- Findings and gap analysis
- Metrics dashboard
- Certification
```

**Supplemental Documentation** (if needed):
```
PERTURBSEQ_DOCUMENTATION_SUPPLEMENT.md
- Missing component documentation
- Advanced technical details
- Internal helper documentation
```

#### 6.2 Git Workflow

```bash
# All work on existing branch
git status

# Stage documentation files
git add PERTURBSEQ_LIBRARY_DOCUMENTATION.md
git add PERTURBSEQ_DOCUMENTATION_AUDIT_REPORT.md
git add PERTURBSEQ_DOCUMENTATION_SUPPLEMENT.md  # if created

# Commit with descriptive message
git commit -m "$(cat <<'EOF'
docs: comprehensive perturbseq library documentation and audit

Complete systematic documentation of perturbseq Python library following
proven 6-phase methodology (previously applied to Mixscale R package).

Deliverables:
- Comprehensive technical documentation (7 modules)
- Full function/class/method inventory
- Algorithm verification against Norman et al. Science 2019
- Integration with analysis notebooks verified
- Complete audit report with certification

Metrics:
- Files documented: X/7
- Components documented: Y/Y
- Algorithmic accuracy: 100%
- Parameter accuracy: 100%
- Audit status: PASS
EOF
)"

# Push to remote
git push -u origin claude/r-package-documentation-methodology-011CUvqpDuh6j2ufexBTSTve
```

#### 6.3 Handoff Checklist

**Before declaring completion:**

- [ ] All documentation files created
- [ ] All files committed to git
- [ ] All commits pushed to remote
- [ ] Audit report complete with certification
- [ ] Metrics dashboard provided
- [ ] User informed of completion
- [ ] Location of all deliverables specified

---

## Success Metrics (Adapted from Mixscale)

### Quantitative Targets

✅ **100% file coverage** - All 7 Python files documented
✅ **100% component coverage** - All classes/functions/methods documented
✅ **100% algorithmic accuracy** - All algorithms verified against code
✅ **100% parameter accuracy** - All parameter specs verified
✅ **100% public API coverage** - Everything in __init__.py fully documented

### Qualitative Targets

✅ **Comprehensiveness** - User can understand library from docs alone
✅ **Accuracy** - No misleading or incorrect information
✅ **Usability** - Clear examples and workflows from actual notebooks
✅ **Traceability** - Code references enable easy source lookup
✅ **Reproducibility** - Another analyst can verify the audit

---

## Python-Specific Adaptations

### Differences from R Package Methodology

**R Package Elements → Python Equivalents:**

| R Package | Python Library |
|-----------|----------------|
| NAMESPACE | __init__.py |
| DESCRIPTION | setup.py / pyproject.toml (if exists) |
| Roxygen2 comments | Docstrings |
| @export | Explicit exports in __init__.py |
| man/ directory | Inline docstrings |
| Vignettes | Jupyter notebooks |
| testthat tests | pytest / unittest (if exists) |

### Python-Specific Checks

**Additional verification steps:**

1. **Type hints** - Document if present, note if missing
2. **Docstring format** - NumPy/Google/Sphinx style?
3. **Class inheritance** - Document parent classes and overridden methods
4. **Magic methods** - Document `__init__`, `__str__`, `__repr__`, etc.
5. **Properties** - Document @property decorators
6. **Private methods** - Note single underscore (internal) vs double underscore (private)
7. **Module-level variables** - Document any constants or configuration

### Tools & Commands (Python-Specific)

```bash
# Find all classes
grep -n "^class " perturbseq/*.py

# Find all functions
grep -n "^def " perturbseq/*.py

# Find all imports (dependencies)
grep -n "^import\|^from" perturbseq/*.py

# Check for type hints
grep -n ":" perturbseq/*.py | grep "def\|class"

# Find docstrings (starting with """)
grep -n '"""' perturbseq/*.py

# Count lines of code
wc -l perturbseq/*.py
```

---

## Execution Instructions

### Start Here

**Phase 0: Begin with context gathering**

1. Read perturbseq/__init__.py
2. Count lines in all modules
3. Create initial file inventory
4. Review 1-2 notebooks to understand usage

**Phase 1: Systematic documentation**

1. Start with Module 1 (cell_population.py - likely core)
2. Document all classes and methods
3. Report progress after each module
4. Continue through all 7 modules

**Phase 2-6: Follow methodology exactly as written**

### Time Estimate

Based on Mixscale results (4,222 lines, 28 functions, 12 hours):

**Perturbseq library estimate:**
- File size: ~156K bytes (estimate ~4,000-5,000 lines based on file sizes)
- Complexity: Likely 10-20 classes, 50-100 functions/methods
- Estimated time: **10-16 hours** for complete analysis

### Critical Success Factors

1. **Read code line-by-line** - Don't assume, verify
2. **Cross-reference notebooks** - Real usage validates understanding
3. **Verify against publication** - Norman et al. provides ground truth
4. **Report progress incrementally** - Module by module updates
5. **Maintain audit trail** - Every verification documented
6. **Zero tolerance for assumptions** - If uncertain, read the code again

---

## Appendix: Repository Context

**Publication:**
Norman, T.M., Horlbeck, M.A., Replogle, J.M., Ge, A.Y., Xu, A., Jost, M., Gilbert, L.A., & Weissman, J.S. "Exploring genetic interaction manifolds constructed from rich single-cell phenotypes", *Science*, 2019.

**Repository Structure:**
```
Perturbseq_GI/
├── README.md
├── perturbseq/                  ← DOCUMENTATION TARGET
│   ├── __init__.py
│   ├── cell_population.py
│   ├── differential_expression.py
│   ├── expression_normalization.py
│   ├── cell_cycle.py
│   ├── transformers.py
│   └── util.py
├── GI_*.ipynb                   ← Usage examples (12 notebooks)
├── maxide.py                    ← Separate: matrix completion
└── onesense.py                  ← Separate: utility
```

**Focus:** Document `perturbseq/` library only (not notebooks or standalone scripts)

**Branch:** claude/r-package-documentation-methodology-011CUvqpDuh6j2ufexBTSTve

**Expected Outcome:** Complete, verified, accurate documentation matching Mixscale quality standards (100% coverage, 100% accuracy, full audit trail).

---

**END OF TASK PROMPT**

**Next Action:** Execute Phase 0 and report initial findings before proceeding to Phase 1.
