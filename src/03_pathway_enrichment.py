"""Pathway/GO enrichment of DE genes via Enrichr (gseapy)."""
import os
import pandas as pd
import gseapy as gp
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

LIBS = {
    "KEGG": "KEGG_2021_Human",
    "GO_BP": "GO_Biological_Process_2021",
    "Reactome": "Reactome_2022",
}

def run(genes, tag):
    frames = []
    for short, lib in LIBS.items():
        try:
            enr = gp.enrichr(gene_list=genes, gene_sets=lib,
                             outdir=None, no_plot=True)
            r = enr.results.copy(); r["library"] = short
            frames.append(r)
            print(f"  {tag}/{short}: {len(r)} terms, "
                  f"{(r['Adjusted P-value']<0.05).sum()} sig")
        except Exception as e:
            print(f"  {tag}/{short} failed: {e}")
    return pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()

def barplot(df, tag, n=12):
    d = df[df["Adjusted P-value"] < 0.05].copy()
    if d.empty:
        print(f"no sig terms for {tag}"); return
    d["score"] = -d["Adjusted P-value"].apply(lambda p: __import__("math").log10(max(p,1e-300)))
    d = d.sort_values("score", ascending=False).head(n).iloc[::-1]
    plt.figure(figsize=(9, 0.5*len(d)+1))
    plt.barh(d["Term"].str.slice(0,55), d["score"], color="#2c7fb8")
    plt.xlabel("-log10(adjusted P)"); plt.title(f"Enriched pathways — {tag} genes")
    plt.tight_layout(); plt.savefig(f"results/enrichment_{tag}.png", dpi=150); plt.close()

def main():
    de = pd.read_csv("data/de_results.csv")
    sig = de[de.significant]
    up = sig[sig.direction=="up"].gene.tolist()
    down = sig[sig.direction=="down"].gene.tolist()
    print(f"enriching {len(up)} up and {len(down)} down genes")

    up_e = run(up, "up"); down_e = run(down, "down")
    if not up_e.empty: up_e.to_csv("data/enrichment_up.csv", index=False); barplot(up_e,"up")
    if not down_e.empty: down_e.to_csv("data/enrichment_down.csv", index=False); barplot(down_e,"down")

    for tag, e in [("UP",up_e),("DOWN",down_e)]:
        if not e.empty:
            print(f"\nTop {tag} pathways:")
            print(e.sort_values("Adjusted P-value").head(6)
                    [["library","Term","Adjusted P-value"]].to_string(index=False))

if __name__ == "__main__":
    main()
