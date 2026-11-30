# Figure 5G — growth phenotypes at 37 °C and 48 °C

**Inputs.** `T37_20240820.csv` and `T48_20241209.csv` contain the growth-state
measurements used for the two temperature plots.

**Code and run.** The portable scripts `code/plot_figure05G_37C.R` and
`code/plot_figure05G_48C.R` were run successfully with `ggplot2`, `dplyr` and
`ggsignif`. Each writes a separate candidate PDF in `output/`. The current
composite crop is also included for exact visual comparison.

The 37 °C data contain tied ceiling values; the legacy comparison annotation
attempt emits a Wilcoxon/`geom_signif` warning and the current composite shows
no p-value at 37 °C. The 48 °C renderer displays the two p-value labels seen in
the current composite (0.025 and 0.03). Separate rerenders reproduce the
plotted data but not the exact composite layout or typography.
