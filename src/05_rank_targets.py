"""Rank candidate drug targets by integrating DE stats + PPI network centrality.
Prioritizes genes OVEREXPRESSED in tumor (actionable for inhibition),
statistically significant, and central in the PPI network."""
import numpy as np, pandas as pd

def z(s):
    s = s.astype(float)
    return (s - s.mean()) / (s.std() + 1e-9)

def main():
    de = pd.read_csv("data/de_results.csv")
    hubs = pd.read_csv("data/network_hubs.csv")[["gene","degree","betweenness"]]

    df = de[de.significant].merge(hubs, on="gene", how="left")
    df["degree"] = df["degree"].fillna(0)
    df["betweenness"] = df["betweenness"].fillna(0)
    df["neglog10_padj"] = -np.log10(df["padj"].clip(lower=1e-300))

    # Candidate inhibition targets: UPregulated in tumor
    up = df[df.direction == "up"].copy()
    up["priority"] = (0.40*z(up.log2FC) +
                      0.30*z(up.neglog10_padj) +
                      0.30*z(up.degree))
    up = up.sort_values("priority", ascending=False)
    up["rank"] = range(1, len(up)+1)

    cols = ["rank","gene","log2FC","padj","degree","betweenness","priority"]
    up[cols].to_csv("data/ranked_targets.csv", index=False)
    print("Top 20 candidate drug targets (overexpressed in tumor):")
    print(up[cols].head(20).to_string(index=False))

    # also record the down-regulated hub module (biology, not inhibition targets)
    down_hub = df[(df.direction=="down") & (df.degree>0)].sort_values("degree", ascending=False)
    down_hub[["gene","log2FC","padj","degree"]].head(15).to_csv(
        "data/downregulated_hub_module.csv", index=False)

if __name__ == "__main__":
    main()
