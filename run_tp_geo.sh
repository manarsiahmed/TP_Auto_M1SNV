#!/bin/bash
# ===============================================
# TP_Auto_M1SNV - Automatic Execution Script
# University of Batna 2
# ===============================================

echo "🚀 Launching TP_Auto_M1SNV"
sleep 1

echo "📦 Installing Python libraries..."
pip install --quiet GEOparse pandas matplotlib seaborn biopython scipy

echo "▶️ Executing main script..."
PYTHONIOENCODING=utf-8 python tp_geo_main.py

echo "✅ TP complete. Check the results/ folder for graphs and files."