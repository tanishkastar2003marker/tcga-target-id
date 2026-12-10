# Candidate Drug Targets in Lung Adenocarcinoma — Write-up

**Dataset:** [GSE19804](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE19804)
— 60 **matched tumor / adjacent-normal** pairs from non-smoking female lung
adenocarcinoma patients (Affymetrix HG-U133 Plus 2.0). A paired design removes
between-patient variation and gives high statistical power.

## Summary

Starting from raw microarray data, a paired differential-expression analysis
across 21,755 genes identified **1,222 significantly dysregulated genes**
(FDR < 0.05, |log₂FC| ≥ 1): **394 up- and 828 down-regulated** in tumor.
Pathway enrichment and a STRING protein–protein-interaction (PPI) network
resolved two coherent biological programs, and an integrated score nominated a
shortlist of candidate drug targets — several of which are **established or
clinical-stage oncology targets**, validating the approach.

## 1. The two programs

| Program | Direction | Enriched pathways (FDR) | Interpretation |
|---------|-----------|-------------------------|----------------|
| **Proliferation** | up in tumor | mitotic spindle organization (2e-11), Cell Cycle / Mitotic (3e-9), cell-cycle checkpoints | Uncontrolled tumor cell division |
| **Stroma / vasculature / immunity** | down in tumor | regulation of angiogenesis (3e-12), inflammatory response (2e-9), ERK1/2 cascade, cell migration | Loss of normal lung endothelial & immune tissue |

The PPI network (105 nodes, 186 high-confidence edges, STRING score ≥ 0.7)
separates cleanly into these two modules:

- a tight **up-regulated mitotic hub cluster** — CDC20, TOP2A, BIRC5, UBE2C,
  NUSAP1, ZWINT, CENPF, BUB1B, KIF20A, CCNB2, HMMR, ANLN;
- a **down-regulated endothelial module** — CDH5, PECAM1, VWF, TEK, CLDN5,
  ROBO4, TIE1 — reflecting the vasculature of normal lung being diluted out in
  tumor tissue.

![network](results/string_network.png)

## 2. Ranking candidate targets

For *actionable inhibition* targets we require a gene to be **over-expressed**
in tumor (so that inhibiting it is therapeutically rational), statistically
robust, and **central** in the disease network. We score each up-regulated
significant gene:

```
priority = 0.40·z(log2FC) + 0.30·z(−log10 FDR) + 0.30·z(network degree)
```

### Top 12 candidate targets

| Rank | Gene | log₂FC | FDR | Network degree | Notes |
|-----:|------|-------:|----:|---------------:|-------|
| 1 | **SPP1** (osteopontin) | +4.5 | 6e-19 | 2 | Secreted; pro-metastatic; antibody-tractable |
| 2 | **TOP2A** | +2.6 | 9e-16 | 14 | Target of approved topoisomerase-II inhibitors (etoposide, doxorubicin) |
| 3 | COL10A1 | +3.8 | 1e-20 | 3 | Tumor-stroma remodeling |
| 4 | COL11A1 | +3.3 | 2e-14 | 6 | Tumor-stroma remodeling |
| 5 | ANLN | +2.5 | 6e-14 | 10 | Cytokinesis; proliferation marker |
| 6 | ZWINT | +1.8 | 1e-15 | 13 | Kinetochore |
| 7 | **CDC20** | +1.8 | 3e-13 | 14 | APC/C activator; actively pursued MOA |
| 8 | HMMR | +1.9 | 2e-13 | 13 | Spindle; high betweenness |
| 9 | CTHRC1 | +3.2 | 2e-18 | 1 | Secreted; pro-invasion |
| 10 | NUSAP1 | +1.7 | 1e-13 | 13 | Spindle assembly |
| 11 | **BUB1B** | +1.8 | 4e-13 | 12 | Spindle-assembly checkpoint kinase |
| 12 | **BIRC5** (survivin) | +1.7 | 1e-12 | 13 | Apoptosis inhibitor; multiple clinical-stage inhibitors |

*(full list: `data/ranked_targets.csv`)*

### Druggability cross-check (ChEMBL)

Top candidates map to **curated single-protein targets** in ChEMBL with solved
structures — e.g. **BIRC5 / survivin** (`CHEMBL5989`, 30+ PDB entries) and
**KIF20A** (`CHEMBL2021753`) — confirmed programmatically via the ChEMBL API.
**TOP2A** is the molecular target of front-line topoisomerase-II chemotherapy,
and **BIRC5, CDC20, KIF20A and BUB1B** are all the subject of active oncology
drug-discovery programs. That established targets surface near the top of a
purely data-driven ranking is strong evidence the pipeline is working.

## 3. What this demonstrates

- End-to-end handling of real omics data: normalization, **paired** DE, multiple-testing control.
- Biological interpretation via pathway enrichment and network topology.
- Translating statistics into a **prioritized, druggability-aware target list**.

## Caveats
Expression-only evidence; a full campaign would add copy-number/mutation data,
dependency screens (DepMap), survival association, and tumor-purity
deconvolution to separate malignant-cell signal from stromal composition
changes (the down-regulated endothelial module is partly the latter).
