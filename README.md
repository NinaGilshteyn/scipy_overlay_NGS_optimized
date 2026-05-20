# scipy_overlay_NGS_optimized

**Author:** Nina Gilshteyn, M.S.  
**Affiliation:** Deeds Lab, UCLA — Department of Integrative Biology & Physiology  
**Profile:** [ninagilshteyn.github.io](https://ninagilshteyn.github.io) · [github.com/NinaGilshteyn](https://github.com/NinaGilshteyn)

---

## Overview

Python toolkit for fitting parametric distributions to single-cell RNA-seq (scRNA-seq) count data and generating publication-quality overlay figures. Developed in support of:

> Gilshteyn, N. (2024). *The Biology is in The Tails: Skewness and Upregulation in scRNA-seq.*  
> UCLA. ProQuest ID: Gilshteyn_ucla_0031N_23577. Merritt ID: ark:/13030/m5b96p3g.  
> Retrieved from https://escholarship.org/uc/item/8p46s4ck

**Manuscript in preparation:** *"The Biology is in The Tails: Skewness and Upregulation in scRNA-seq Data"*

The central statistical idea: the **weight** (mean − median) of a gene's expression distribution captures skewness driven by upregulated cells, and can be used as a biologically interpretable summary statistic alongside standard tests.

---

## Files

| File | Description |
|---|---|
| `mod_pmf.py` | Fits Negative Binomial, Poisson, and Zero-Inflated Negative Binomial (ZINB) distributions to single-gene expression data; overlays theoretical PMF on observed histogram |
| `FINAL_overlay_function.py` | Core histogram-overlay plotting function; colorblind-friendly palette; log y-axis; Adobe Illustrator-compatible output |
| `FINAL_mod_adobe_axis_size.py` | Utility to size matplotlib figures to exact point dimensions for direct import into Adobe Illustrator; exports `.eps` and `.png` |
| `mod_2Gene_Comparison.py` | Bootstrap confidence intervals and permutation p-values for Δmean, Δmedian, and metaweight (&#124;Δmean&#124; − &#124;Δmedian&#124;) between two groups |
| `get_stats.py` | Computes per-gene means, medians, and weights from an expression matrix; filters by median range; saves ranked output to CSV |
| `FINAL_GET_FIG3A-H.py` | Driver script reproducing Figure 3A–H: processes DMSO and Dasatinib conditions across a panel of 15 marker genes, fits all three parametric models, and writes figures to disk |

---

## Key Statistical Quantities

| Quantity | Definition |
|---|---|
| Weight (W) | mean − median; captures distributional skew toward high-expressing cells |
| Δmean | mean(group 1) − mean(group 2) |
| Δmedian | median(group 1) − median(group 2) |
| Metaweight | &#124;Δmean&#124; − &#124;Δmedian&#124;; tests whether the shift between conditions lives in the tail |

---

## Parametric Models (`mod_pmf.py`)

- **Negative Binomial (NB):** fit by method of moments; handles overdispersion common in scRNA-seq
- **Poisson:** fit to mean; baseline comparison
- **Zero-Inflated Negative Binomial (ZINB):** extends NB with an estimated extra-zero probability `π`, addressing dropout

Each model outputs `.png` and `.eps` overlay figures and saves fitted parameters to CSV.

---

## Dependencies

```
numpy
pandas
scipy
matplotlib
seaborn
```

Install with:

```bash
pip install numpy pandas scipy matplotlib seaborn
```

---

## Input Format

Scripts expect a CSV with cells as columns and genes as rows (or transposable to that orientation). Example usage in `FINAL_GET_FIG3A-H.py`:

```python
df = pd.read_csv('pos_subset_rep1_DMSO.csv', header=0, index_col=0)
df = df.drop('GeneName', axis=1)
df = df.T  # genes as columns, cells as rows
```

---

## Output

- `.png` / `.eps` histogram overlays per gene per model
- `.csv` files with fitted parameters, bootstrap confidence intervals, and permutation p-values
- Figures are pre-sized for direct import into Adobe Illustrator at specified point dimensions

---

## Citation

If you use this code, please cite:

> Gilshteyn, N. (2024). *The Biology is in The Tails: Skewness and Upregulation in scRNA-seq.*  
> UCLA. ProQuest ID: Gilshteyn_ucla_0031N_23577.  
> https://escholarship.org/uc/item/8p46s4ck
