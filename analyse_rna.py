'''Gene expression analysis pipeline program'''

#Import libraries
import os
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler
from sklearn.ensemble import RandomForestClassifier
from sklearn.model_selection import train_test_split
from sklearn.metrics import accuracy_score, f1_score

#Subprograms

def run_analysis_pipeline(counts_path, meta_path):
    '''
    Performs Log2-CPM normalization, PCA visualization, and Random Forest classification.
    
    Arguments:
        counts_path (str): Path to the CSV containing raw gene counts.
        meta_path (str): Path to the CSV containing sample metadata.
    '''

    # Data Loading
    counts = pd.read_csv(counts_path, index_col=0)
    meta = pd.read_csv(meta_path)

    # Log2 CPM Normalization
    cpm = (counts / counts.sum()) * 1e6
    log2_cpm = np.log2(cpm + 1).T

    # PCA & Standardization
    scaled_data = StandardScaler().fit_transform(log2_cpm)
    pca = PCA(n_components=2)
    pca_coords = pca.fit_transform(scaled_data)

    # Visualization: PCA
    plt.figure(figsize=(13, 6))
    sns.scatterplot(x=pca_coords[:,0], y=pca_coords[:,1], hue=meta['Condition'], s=80)
    plt.title("Transcriptomic PCA: Sample Segregation", fontsize=14, pad=15)
    plt.legend(title="Condition", bbox_to_anchor=(1.12, 1), loc='upper right', borderaxespad=0., shadow = True)


    #Labels
    plt.xlabel(f"PC1 ({pca.explained_variance_ratio_[0]:.1%} Variance)", fontsize=11)
    plt.ylabel(f"PC2 ({pca.explained_variance_ratio_[1]:.1%} Variance)", fontsize=11)

    plt.savefig("results/pca_plot.png")



    # ML: Random Forest Classifier
    x_train, x_test, y_train, y_test = train_test_split(
        log2_cpm,
        meta['Condition'],
        test_size=0.3,
        random_state=42,
        stratify=meta['Condition'],
    )
    rf = RandomForestClassifier(n_estimators=100, random_state=42)
    rf.fit(x_train, y_train)

    # Generate predictions on the test set
    y_pred = rf.predict(x_test)

    accuracy = accuracy_score(y_test, y_pred)
    f1 = f1_score(y_test, y_pred, average = 'weighted')

    #print metrics
    print("\n--- RANDOM FOREST PERFORMANCE METRICS ---")
    print(f"Classification Accuracy: {accuracy:.4f}")
    print(f"F1 Score: {f1:.4f}")
    print("-----------------------------------------\n")

    # Feature Importance Extraction
    importances = pd.Series(rf.feature_importances_, index=log2_cpm.columns).sort_values(ascending=False)
    plt.figure(figsize=(10, 8)) 
    importances.head(10).plot(kind='barh', color='royalblue', edgecolor='black')
    plt.gca().invert_yaxis()

    #Further formatting
    plt.xlabel("Importance Score")
    plt.title("Top 10 Biomarkers (Random Forest Feature Importance)")
    plt.tight_layout()
    plt.savefig("results/feature_importance.png")


#main program

if __name__ == "__main__":
    os.makedirs("results", exist_ok=True)
    run_analysis_pipeline("data/raw_counts.csv", "data/metadata.csv")
