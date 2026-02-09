# RNA-Seq Discovery & AI Biomarker Pipeline

An end-to-end, code-driven RNA-Seq analysis workflow on fully simulated data. The pipeline demonstrates data simulation, QC via PCA, supervised biomarker ranking, and differential expression with a volcano plot.

## Technical Overview
The dataset is synthetically generated to provide a controlled ground truth for validation. No external data is used.

## What It Does
- Simulates RNA-Seq count data with log-normal noise and an injected treatment signal.
- Normalizes to log2-CPM and performs PCA for quality control.
- Trains a Random Forest classifier and ranks features by importance.
- Performs per-gene t-tests and visualizes differential expression with a volcano plot.

## Methods (Code-Accurate)
- `generate_data.py`: 1,500 genes, 20 samples (10 Control, 10 Treated), 50 biomarkers with a 4.5x treated fold-change; log-normal mean=2.0, sigma=0.8; counts rounded to integers; fixed seed=42. Outputs `data/raw_counts.csv` and `data/metadata.csv`.
- `analyse_rna.py`: log2-CPM normalization, StandardScaler, PCA (2 components), and Random Forest (100 trees, stratified split). Saves `results/pca_plot.png` and `results/feature_importance.png`.
- `volcano_plot.py`: per-gene t-tests, log2 fold-change, and thresholds of `|log2FC| > 1` with `p < 0.05`. Saves `results/volcano_plot.png`.

## Requirements
- Python 3.13
- Install dependencies: `python -m pip install -r requirements.txt`

## Run The Pipeline
The pipeline wrapper is Bash, so use Git Bash or WSL on Windows.

```bash
bash run_pipeline.sh
```

Or run step-by-step:

```bash
python generate_data.py
python analyse_rna.py
python volcano_plot.py
```

## Outputs
- `data/raw_counts.csv` and `data/metadata.csv` (generated data; gitignored)
- `results/pca_plot.png`
- `results/feature_importance.png`
- `results/volcano_plot.png`
- `logs/*.log` (pipeline logs; gitignored)

## Repository Notes
- `results/` is ignored except for the three plots above, which are tracked for README visualization.
- No external datasets or acknowledgments are required.

## License
MIT
