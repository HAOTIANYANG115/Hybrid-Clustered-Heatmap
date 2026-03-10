# 🧬 Dual-Scale Clustered Genomic Heatmap

![R version](https://img.shields.io/badge/R-%3E%3D%204.1.0-blue.svg)
![ComplexHeatmap](https://img.shields.io/badge/Bioconductor-ComplexHeatmap-brightgreen.svg)
![License: MIT](https://img.shields.io/badge/License-MIT-green.svg)

> **A publication-ready R script for visualizing micro-scale point mutations (e.g., SNP distances) and macro-scale genomic similarity (e.g., FastANI) simultaneously.**

When tracking transmission dynamics or clonal outbreaks in genomic epidemiology, it is crucial to present multi-scale evidence. This script uses the `ComplexHeatmap` package to split two symmetrical matrices into the upper and lower triangles of a single heatmap, automatically clustering strains to reveal clonal blocks.

## ✨ Key Features

* **🔄 Hierarchical Clustering**: Automatically clusters strains based on the upper matrix (e.g., SNP distance) and accurately maps the visual cells without scrambling the split triangles.
* **🎨 Dual-Color Gradients**: Independent color scales for upper and lower triangles to prevent visual merging of highly correlated biological data.
* **🏷️ Metadata Annotation Bars**: Surround the heatmap with metadata tracks (e.g., isolation source, farm, year) to instantly spot epidemiological links within clonal clusters.
* **📐 Anti-Aliased Diagonal**: Utilizes grid decoration to overlay a smooth, thick white line across the diagonal, eliminating the jagged pixelation common in split heatmaps.

## 📦 Prerequisites

The script automatically checks and installs dependencies:
`ComplexHeatmap` (Bioconductor), `circlize`, `grid`, `svglite`

## 🚀 Quick Start

1. Clone this repository.
2. Open `Hybrid_Clustered_Heatmap.R`.
3. **Run the Dummy Data Block:** Uncomment the `[OPTIONAL] DUMMY DATA GENERATOR` section to instantly test the script and see the resulting SVG.
4. **Use your own data:** Prepare two perfectly symmetrical Tab-separated `.txt` matrices. Update the `USER CONFIGURATION` section with your file paths and color preferences.

## 📊 Expected Input Format

Your matrices (e.g., `snp.txt` and `ani.txt`) should be symmetric with identical row and column names:

| Strain  | Strain_1 | Strain_2 | Strain_3 |
|---------|----------|----------|----------|
| Strain_1| 0        | 2        | 85       |
| Strain_2| 2        | 0        | 88       |
| Strain_3| 85       | 88       | 0        |

## 🤝 Contributing & License
Pull requests are welcome! 欢迎提交 PR 或 Issue 共同完善。
Licensed under the [MIT License](https://choosealicense.com/licenses/mit/).