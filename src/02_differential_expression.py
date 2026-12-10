"""Paired differential expression: tumor vs matched normal (GSE19804)."""
import numpy as np, pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

FDR = 0.05
LFC = 1.0  # |log2 fold-change| >= 1  (2x)

def main():
    X = pd.read_csv("data/expression_genes.csv", index_col=0)
    samples = pd.read_csv("data/samples.csv")

    # log2 transform if data looks linear (large dynamic range)
    if X.to_numpy().max() > 50:
        X = np.log2(X.clip(lower=1))
        print("applied log2 transform")

    # align paired columns
    tum = samples[samples.group=="tumor"].set_index("patient")["gsm"]
    nor = samples[samples.group=="normal"].set_index("patient")["gsm"]
    pats = sorted(set(tum.index) & set(nor.index), key=int)
    Xt = X[tum.loc[pats].values]   # genes x patients (tumor)
    Xn = X[nor.loc[pats].values]   # genes x patients (normal)
    print(f"{len(pats)} matched pairs, {X.shape[0]} genes")

    diff = Xt.values - Xn.values              # per-gene, per-patient log2 diff
    log2fc = diff.mean(axis=1)
    t, p = stats.ttest_rel(Xt.values, Xn.values, axis=1)
    p = np.nan_to_num(p, nan=1.0)
    padj = multipletests(p, method="fdr_bh")[1]

    res = pd.DataFrame({"gene": X.index, "log2FC": log2fc,
                        "t": t, "pvalue": p, "padj": padj}).sort_values("padj")
    res["significant"] = (res.padj < FDR) & (res.log2FC.abs() >= LFC)
    res["direction"] = np.where(res.log2FC > 0, "up", "down")
    res.to_csv("data/de_results.csv", index=False)

    sig = res[res.significant]
    print(f"significant (FDR<{FDR}, |log2FC|>={LFC}): {len(sig)} "
          f"(up {sum(sig.direction=='up')}, down {sum(sig.direction=='down')})")
    print("\nTop 10 by FDR:")
    print(res.head(10)[["gene","log2FC","padj"]].to_string(index=False))

    # volcano
    plt.figure(figsize=(7,6))
    nl10 = -np.log10(res.padj.clip(lower=1e-300))
    plt.scatter(res.log2FC, nl10, s=6, c="lightgray", label="ns")
    s = res[res.significant]
    plt.scatter(s.log2FC, -np.log10(s.padj.clip(lower=1e-300)), s=8,
                c=np.where(s.direction=="up","#c0392b","#2471a3"))
    for _, r in res.head(12).iterrows():
        plt.annotate(r.gene, (r.log2FC, -np.log10(max(r.padj,1e-300))),
                     fontsize=7, alpha=0.8)
    plt.axhline(-np.log10(FDR), ls="--", c="gray", lw=0.8)
    plt.axvline(LFC, ls="--", c="gray", lw=0.8); plt.axvline(-LFC, ls="--", c="gray", lw=0.8)
    plt.xlabel("log2 fold-change (tumor / normal)"); plt.ylabel("-log10 FDR")
    plt.title("GSE19804 lung adenocarcinoma — paired DE volcano")
    plt.tight_layout(); plt.savefig("results/volcano.png", dpi=150); plt.close()

    # heatmap of top 40 DE genes
    top = res.head(40).gene.tolist()
    Z = X.loc[top]
    Z = (Z.sub(Z.mean(axis=1), axis=0)).div(Z.std(axis=1)+1e-9, axis=0)
    order = list(tum.loc[pats].values) + list(nor.loc[pats].values)
    Z = Z[order]
    plt.figure(figsize=(10,8))
    plt.imshow(Z.values, aspect="auto", cmap="RdBu_r", vmin=-2, vmax=2)
    plt.colorbar(label="z-score"); plt.yticks(range(len(top)), top, fontsize=6)
    plt.xticks([len(pats)/2, len(pats)*1.5], ["tumor","normal"])
    plt.axvline(len(pats)-0.5, c="k", lw=1)
    plt.title("Top 40 differentially expressed genes")
    plt.tight_layout(); plt.savefig("results/heatmap_top40.png", dpi=150); plt.close()

if __name__ == "__main__":
    main()
