#!/bin/bash

# =================================================================
# Project: RNA-Seq & AI Pipeline
# Purpose: Automate the end-to-end Transcriptomic Workflow
# =================================================================

echo "-------------------------------------------------------"
echo "STARTING BIOINFORMATICS PIPELINE: $(date)"
echo "-------------------------------------------------------"

# 1. Environment Setup
echo "[*] Step 1: Creating directory structure..."
mkdir -p data results logs

# 2. Data Generation
echo "[*] Step 2: Running Synthetic Data Generation..."
python generate_data.py > logs/data_gen.log 2>&1

if [ $? -eq 0 ]; then
    echo "[+] Data generation successful."
else
    echo "[!] ERROR: Data generation failed. Check logs/data_gen.log"
    exit 1
fi

# 3. Core Analysis & ML
echo "[*] Step 3: Running RNA Analysis..."
python analyse_rna.py > logs/analysis.log 2>&1

if [ $? -eq 0 ]; then
    echo "[+] RNA analysis successful."
else
    echo "[!] ERROR: RNA analysis failed. Check logs/analysis.log"
    exit 1
fi

echo "-------------------------------------------------------"
echo "PIPELINE INITIALIZATION COMPLETE"
echo 

# 4. Statistical Validation (Volcano Plot)
echo "[*] Step 4: Generating Statistical Volcano Plot..."
python volcano_plot.py >> logs/volcano.log 2>&1

if [ $? -eq 0 ]; then
    echo "[+] Pipeline fully executed. All results in /results/."
else
    echo "[!] ERROR: Volcano Plot failed. Check logs/volcano.log"
    exit 1
fi