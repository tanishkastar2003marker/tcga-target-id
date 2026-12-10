# Target Identification from Cancer Omics

A reproducible pipeline that goes from a **public cancer transcriptomics
dataset** to a **ranked, druggability-aware list of candidate drug targets** —
via differential expression, pathway enrichment, and protein-network analysis.

**Disease / data:** lung adenocarcinoma, [GSE19804](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE19804)
(60 **matched tumor / adjacent-normal pairs**, Affymetrix HG-U133 Plus 2.0).

> 📄 **[Read the full target write-up → `TARGETS.md`](TARGETS.md)**

### In plain English

To design a cancer drug you first need to know *which* protein to attack. This
project starts from public gene-activity data for 60 lung-cancer patients, each
with a tumor sample and a matched healthy sample. For all 21,755 genes it
compares tumor vs healthy and finds **1,222 genes behaving abnormally**. It then
groups those genes by biological function (showing cell-division genes switched
up and blood-vessel/immune genes switched down), maps how the gene products
interact using the STRING database, and ranks the most promising **candidate
drug targets** by combining how abnormal, how statistically strong, and how
central each gene is. The top hits (TOP2A, CDC20, BIRC5, KIF20A) are genes that
real cancer drugs already target — confirming the method recovers real biology.

---

## Headline results

- **1,222** significantly dysregulated genes (paired test, FDR < 0.05, |log₂FC| ≥ 1): 394 up, 828 down.
- Enrichment cleanly separates a tumor **proliferation / cell-cycle** program (up)
  from loss of **angiogenesis, inflammation and ERK signaling** (down).
- A STRING PPI network resolves an up-regulated **mitotic hub cluster** and a
  down-regulated **endothelial module**.
- Integrated ranking nominates targets including **TOP2A, CDC20, BIRC5
  (survivin), KIF20A, BUB1B** — established / clinical-stage oncology targets,
  confirming the pipeline recovers real biology.

<p float="left">
  <img src="results/volcano.png" width="45%"/>
  <img src="results/string_network.png" width="45%"/>
</p>
<p float="left">
  <img src="results/enrichment_up.png" width="45%"/>
  <img src="results/enrichment_down.png" width="45%"/>
</p>

---

## Pipeline

| Step | What happens | File |
|------|--------------|------|
| 1 | Download GSE19804 series matrix + GPL570 annotation (HTTPS), build gene-level expression matrix | `src/01_fetch_geo.py` |
| 2 | **Paired** differential expression (tumor vs matched normal), BH-FDR, volcano + heatmap | `src/02_differential_expression.py` |
| 3 | Pathway / GO enrichment of up- & down-genes via **Enrichr** (KEGG, GO-BP, Reactome) | `src/03_pathway_enrichment.py` |
| 4 | **STRING** PPI network of top DE genes; degree & betweenness centrality; hub detection | `src/04_network_analysis.py` |
| 5 | Integrate DE + network into a ranked candidate-target list | `src/05_rank_targets.py` |

## Reproduce

```bash
pip install -r requirements.txt
python src/01_fetch_geo.py                 # ~30 MB, HTTPS (no FTP)
python src/02_differential_expression.py   # -> data/de_results.csv, volcano, heatmap
python src/03_pathway_enrichment.py        # -> enrichment plots + tables
python src/04_network_analysis.py          # -> STRING network + hubs
python src/05_rank_targets.py              # -> data/ranked_targets.csv
```

Outputs: plots in `results/`, tables in `data/`.

## Methods notes
- **Paired design:** every tumor is matched to the same patient's normal tissue,
  analyzed with a paired t-test — far more powerful than an unpaired comparison.
- **Probe→gene:** multiple probes per gene collapsed to the highest-mean-expression probe.
- **Multiple testing:** Benjamini–Hochberg FDR throughout.
- **High-confidence network:** STRING interactions filtered at score ≥ 0.7.

## Tech
pandas · scipy · statsmodels · gseapy (Enrichr) · STRING API · networkx · matplotlib

## Data & license
Expression data: NCBI GEO [GSE19804](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE19804)
(Lu et al., 2010), public domain. Enrichment via [Enrichr](https://maayanlab.cloud/Enrichr/);
interactions via [STRING](https://string-db.org/). Code: MIT.
