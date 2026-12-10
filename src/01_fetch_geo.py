"""Download GSE19804 (lung adenocarcinoma, 60 paired tumor/normal, GPL570) via HTTPS
and build a gene-level expression matrix. No FTP (proxy-friendly)."""
import os, gzip, io, re
import requests
import numpy as np, pandas as pd

GSE = "GSE19804"
SERIES = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE19nnn/GSE19804/matrix/GSE19804_series_matrix.txt.gz"
GPL570 = "https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPLnnn/GPL570/annot/GPL570.annot.gz"

def download(url, path):
    if os.path.exists(path) and os.path.getsize(path) > 1000:
        print("cached", path); return
    r = requests.get(url, timeout=600, stream=True); r.raise_for_status()
    with open(path, "wb") as f:
        for chunk in r.iter_content(1 << 20):
            f.write(chunk)
    print("downloaded", path, os.path.getsize(path), "bytes")

def parse_series_matrix(path):
    with gzip.open(path, "rt", errors="replace") as f:
        lines = f.readlines()
    gsm_ids, titles, sources, chars = [], [], [], []
    tbl_start = None
    for i, ln in enumerate(lines):
        if ln.startswith("!Sample_geo_accession"):
            gsm_ids = re.findall(r'"([^"]+)"', ln)
        elif ln.startswith("!Sample_title"):
            titles = re.findall(r'"([^"]*)"', ln)
        elif ln.startswith("!Sample_source_name_ch1"):
            sources = re.findall(r'"([^"]*)"', ln)
        elif ln.startswith("!Sample_characteristics_ch1") and not chars:
            chars = re.findall(r'"([^"]*)"', ln)
        elif ln.startswith("!series_matrix_table_begin"):
            tbl_start = i + 1
            break
    # table
    tbl_lines = []
    for ln in lines[tbl_start:]:
        if ln.startswith("!series_matrix_table_end"):
            break
        tbl_lines.append(ln)
    X = pd.read_csv(io.StringIO("".join(tbl_lines)), sep="\t", index_col=0)
    X.columns = [c.strip('"') for c in X.columns]
    X.index.name = "ID_REF"

    # labels from titles/sources
    def label(s):
        s = s.lower()
        if any(k in s for k in ["normal","adjacent","non-tumor","non tumor"]): return "normal"
        if any(k in s for k in ["cancer","tumor","tumour","carcinoma","adeno"]): return "tumor"
        return "unknown"
    src = titles if titles else sources
    groups = pd.Series({g: label(t) for g, t in zip(gsm_ids, src)}, name="group")
    groups = groups.reindex(X.columns)
    return X, groups, src[:4]

def parse_gpl570(path):
    with gzip.open(path, "rt", errors="replace") as f:
        rows = [ln for ln in f if not ln.startswith(("#","^","!"))]
    ann = pd.read_csv(io.StringIO("".join(rows)), sep="\t", low_memory=False)
    sym_col = next(c for c in ann.columns if c.strip().lower() in
                   ("gene symbol","gene_symbol","symbol"))
    id_col = next(c for c in ann.columns if c.strip().lower() == "id")
    ann = ann[[id_col, sym_col]].rename(columns={id_col:"ID", sym_col:"symbol"})
    ann["symbol"] = ann["symbol"].astype(str).str.split("///").str[0].str.strip()
    ann = ann[(ann.symbol != "") & (ann.symbol.str.lower() != "nan")]
    return ann.set_index("ID")["symbol"].to_dict()

def main():
    os.makedirs("data", exist_ok=True)
    download(SERIES, "data/series_matrix.txt.gz")
    download(GPL570, "data/GPL570.annot.gz")

    X, groups, sample_preview = parse_series_matrix("data/series_matrix.txt.gz")
    print("probes x samples:", X.shape, "| sample titles:", sample_preview)
    print(groups.value_counts().to_dict())

    probe2sym = parse_gpl570("data/GPL570.annot.gz")
    X = X.loc[X.index.isin(probe2sym)]
    X.index = X.index.map(probe2sym)
    X["__m"] = X.mean(axis=1)
    X = X.sort_values("__m", ascending=False).groupby(level=0).first().drop(columns="__m")
    print("genes x samples:", X.shape)

    X.to_csv("data/expression_genes.csv")
    groups.to_csv("data/sample_groups.csv")
    print("saved data/expression_genes.csv, data/sample_groups.csv")

if __name__ == "__main__":
    main()
