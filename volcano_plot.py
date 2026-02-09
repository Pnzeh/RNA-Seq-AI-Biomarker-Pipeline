#Import libraries

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from scipy import stats

#Subprograms

def perform_dea():
    """
    Conducts Differential Expression Analysis (DEA) and generates a Volcano Plot.
    Identifies statistically significant genes based on Fold-Change and P-value.
    """
    counts = pd.read_csv("data/raw_counts.csv", index_col=0)
    meta = pd.read_csv("data/metadata.csv")

    ctrl_idx = meta[meta['Condition'] == 'Control']['SampleID']
    trtd_idx = meta[meta['Condition'] == 'Treated']['SampleID']

    results = []
    for gene in counts.index:
        c, t = counts.loc[gene, ctrl_idx], counts.loc[gene, trtd_idx]
        l2fc = np.log2(t.mean() / c.mean())
        _, p = stats.ttest_ind(c, t)
        results.append({'Gene': gene, 'log2FC': l2fc, 'p_value': p})

    df = pd.DataFrame(results)
    df['-log10P'] = -np.log10(df['p_value'])

    # Visualization: Volcano Plot
    fig, ax = plt.subplots(figsize=(16, 8))
    #Declaring categories 
    up = df[(df['log2FC'] > 1) & (df['p_value'] < 0.05)]
    down = df[(df['log2FC'] < -1) & (df['p_value'] < 0.05)]
    ns = df[(df['p_value'] >= 0.05) | (df['log2FC'].abs() <= 1)]

    # Plotting each group
    ax.scatter(ns['log2FC'], ns['-log10P'], c='grey', alpha=0.4, s=15, label='Not Significant')
    ax.scatter(up['log2FC'], up['-log10P'], c='#ee6c4d', alpha=0.7, s=25, label='Upregulated (FC > 2, P < 0.05)')
    ax.scatter(down['log2FC'], down['-log10P'], c='#3d5a80', alpha=0.7, s=25, label='Downregulated (FC < 0.5, P < 0.05)')

    # Vertical threshold lines
    ax.axvline(x=1, color='black', linestyle='--', alpha=0.5, linewidth=1)
    ax.axvline(x=-1, color='black', linestyle='--', alpha=0.5, linewidth=1)
    ax.axhline(y=-np.log10(0.05), color='black', linestyle='--', alpha=0.5, linewidth=1)

    # Legend
    ax.legend(
        bbox_to_anchor=(1.01, 1),
        loc='upper left',
        fontsize=10,
        frameon=True,
        shadow=True,
        borderaxespad=0.0
    )
    fig.subplots_adjust(right=0.82)

    ax.set_title("Differential Expression: Treated vs Control", fontsize=14, pad=20)
    ax.set_xlabel("log2(Fold Change)", fontsize=12)
    ax.set_ylabel("-log10(P-value)", fontsize=12)
    ax.grid(alpha=0.2)



    fig.savefig("results/volcano_plot.png", bbox_inches='tight', pad_inches=0.1)

#main program

if __name__ == "__main__":
    perform_dea()
