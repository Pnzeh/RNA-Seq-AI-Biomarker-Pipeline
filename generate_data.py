#Import libraries
import os
import pandas as pd
import numpy as np

#Subprograms

def generate_rna_data(n_genes=1500, n_samples=20, biomarker_count=50, seed=42):
    """
        Simulates a raw counts matrix and metadata for RNA-Seq analysis.
        
        Args:
            n_genes (int): Total number of features (genes).
            n_samples (int): Total number of samples (split 50/50 Control/Treated).
            biomarker_count (int): Number of genes with an injected fold-change signal.
            seed (int): Random seed for reproducible simulated data.
            
        Returns:
            tuple: (pd.DataFrame of counts, pd.DataFrame of metadata)
    """

    rng = np.random.default_rng(seed)
    sample_ids = [f"Sample_{i+1:02d}" for i in range(n_samples)]
    groups = ["Control"] * (n_samples // 2) + ["Treated"] * (n_samples // 2)

    # Baseline expression simulation
    data = rng.lognormal(mean=2.0, sigma=0.8, size=(n_genes, n_samples))

    # Inject 4.5x fold-change signal into biomarker subset
    data[:biomarker_count, (n_samples // 2):] *= 4.5
    data = np.rint(data).astype(int)

    gene_ids = [f"GENE_{i+1:04d}" for i in range(n_genes)]
    counts_df = pd.DataFrame(data, index=gene_ids, columns=sample_ids)

    meta_df = pd.DataFrame({"SampleID": sample_ids, "Condition": groups})

    return counts_df, meta_df

#main program

if __name__ == "__main__":
    os.makedirs("data", exist_ok=True)
    counts, meta = generate_rna_data()
    counts.to_csv("data/raw_counts.csv")
    meta.to_csv("data/metadata.csv", index=False)
