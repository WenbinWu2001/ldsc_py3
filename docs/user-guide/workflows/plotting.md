# Plotting LDSC3 Results

Last updated on: 2026-12-07

The plotting command turns a completed LDSC3 result directory into one concise exploratory figure.
It chooses the plot from the result metadata, so you provide the result root rather than a table or plot type.

## Installation

Matplotlib is included in the default LDSC3 installation; no plotting extra is needed:

```bash
python -m pip install ldsc
```

Figures use a noninteractive backend, so the same command works in a terminal, notebook, or SLURM job without a display server. Plotting remains an explicit post-processing step and never runs automatically with regression.

## Create a plot

```bash
ldsc plot --result-dir tutorial_outputs/trait_h2
```

The figure is saved below the input result:

```text
tutorial_outputs/trait_h2/plots/
  ld_score_regression.png
  diagnostics/
    metadata.json
    plot.log
```

If the fixed plot already exists, the command stops before replacing it. Rerun with `--overwrite` only when you intend to regenerate that plot:

```bash
ldsc plot --result-dir tutorial_outputs/trait_h2 --overwrite
```

The plot command never modifies `h2.tsv`, `rg.tsv`, `partitioned_h2.tsv`, `quantile_h2.tsv`, or another source result. Conversely, overwriting a core result removes its default nested plots so an old figure cannot silently remain beside new numerical results.

## Which result directory produces which plot?

| Analysis you ran | Pass this directory to `--result-dir` | Figure | Scientific question |
| --- | --- | --- | --- |
| `ldsc h2` | Root directory containing `h2.tsv` | Binned LD score regression diagnostic | Do observed mean chi-square statistics increase with LD score in the pattern fitted by LD score regression? |
| `ldsc rg`, all pairs | Root directory containing `rg.tsv` | Lower-triangular genetic-correlation heatmap | Which trait pairs share positive or negative genetic effects, and how uncertain is each estimate? |
| `ldsc rg --anchor-trait ...` | Root directory containing `rg.tsv` | Anchor-trait forest plot | How strongly is each partner trait genetically correlated with one focal trait? |
| Baseline-only functional `ldsc partitioned-h2` | Root directory containing `partitioned_h2.tsv` | Functional heritability-enrichment bars | Which functional annotations carry more or less heritability than expected from their SNP share? |
| Query/cell-type `ldsc partitioned-h2` | Aggregate root containing the query summary `partitioned_h2.tsv` | Query-annotation evidence scatter plot | Which separately fitted queries show stronger nominal evidence after conditioning on the same baseline annotations? |
| `ldsc quantile-h2` | Root directory containing `quantile_h2.tsv` | Continuous-annotation quantile-enrichment bars | Does heritability enrichment change across increasing values of the target annotation? |

Do not pass a cell-type result's internal `diagnostics/query_annotations/<query>/` directory. Each such folder is one baseline-plus-query fit. The plot requires the aggregate root that summarizes successful queries. If regression used `--continue-on-query-error`, skipped queries are absent from the plot and scientific summary; inspect `diagnostics/query_status.tsv` to account for the full attempted query set. Absence from the plot is not evidence of a null association. See [query failure handling](../../reference/results/partitioned-h2.md#query-failures-and-continuation).

## Reading the plots

### Binned LD score regression diagnostic

Each point is one rank bin of SNPs.
The horizontal coordinate is mean LD score and the vertical coordinate is mean chi-square statistic.
The line connects the fitted expectation saved during the original `h2` fit; it is not a new trend fit.
Darker point colors indicate greater relative regression weight.

Use this figure to inspect whether the binned observed pattern broadly follows the fitted LD score regression relationship and whether deviations concentrate in particular LD score ranges.
It is a diagnostic, not an additional SNP heritability estimate.
Current `h2` runs on a single-column LD-score directory always save the exact bin table needed by the plot.
A fit on several LD-score columns has no bin table, and the plot command says so.
Older runs without `diagnostics/ld_score_regression_bins.tsv` must be rerun; the plot command will not reconstruct or approximate the bins.

![Example binned LD score regression diagnostic for mdd2025](../../assets/examples/mdd2025-ld-score-regression.png)

This example is read point by point in [estimate SNP heritability](heritability.md#example-reading-an-h2-result).

### Functional heritability enrichment

Each dark-grey horizontal bar is an annotation's heritability enrichment. The error bar is one block-jackknife standard error. The dashed grey line at enrichment 1 is the null expectation that an annotation's share of heritability equals its share of SNPs.

Values above 1 indicate enrichment; values below 1 indicate depletion. Overlapping annotations and correlated LD scores mean bars are not independent. The plot intentionally does not display functional coefficients or p-values.

The plot draws only binary annotations.
For a continuous annotation, such as the MAF-adjusted annotations of baselineLD v2.2, the share of SNPs is a sum of annotation values that can be near zero or negative, so its enrichment can be extreme and would compress every other bar.
Continuous annotations, as classified in `annotation_types` of the result metadata, are therefore left out: a note under the figure gives their number, `plots/diagnostics/metadata.json` lists them under `omitted_continuous_annotations`, and the plot log names them.
Their values remain in `partitioned_h2.tsv`; read their `coefficient` and `coefficient_p` there, or summarize one of them with [`ldsc quantile-h2`](../../reference/results/quantile-h2.md).
Annotations classified `unknown`, as in an LD-score directory converted by an earlier LDSC3 version, are drawn.
If every annotation is continuous, the command stops without writing a figure.

![Example functional heritability enrichment for mdd2025 across the baseline_v1.2 annotations](../../assets/examples/mdd2025-functional-h2-enrichment.png)

This example is read in [partitioned heritability](partitioned-heritability.md#example-baseline-only).

### Query/cell-type annotation evidence

Each point is nominal one-sided \(-\log_{10}(P)\) evidence for one query annotation's positive conditional coefficient. Each query comes from a separate fit that includes the same baseline annotations. A point farther to the right has a smaller nominal p-value.

The plot is an exploratory summary, not a ranking of comparable coefficients.
It shows no multiple-testing correction, threshold, enrichment, or raw coefficient. Apply any study-specific multiplicity procedure outside this plotting utility.

![Example query annotation evidence for mdd2025 and 10 gene lists](../../assets/examples/mdd2025-query-evidence.png)

This example is read in [partitioned heritability](partitioned-heritability.md#example-baseline-plus-queries).

### Continuous-annotation quantile enrichment

Each horizontal bar is the heritability enrichment for one realized quantile of the target annotation. Quantiles are ordered from low to high annotation values, and bar colors become darker at higher quantiles. Bracketed values in the row labels show the realized annotation-value bounds. Error bars are one block-jackknife standard error; the dashed grey line marks enrichment 1.

Look for increasing, decreasing, or non-monotonic patterns across the ordered quantiles. Interpret each bar within the fitted joint partitioned model rather than as a marginal association.

### Genetic-correlation heatmap

Each lower-triangle cell shows genetic correlation \(r_g\), with its block-jackknife SE in parentheses. Blue indicates negative correlation and red indicates positive correlation. The upper triangle is intentionally empty because it would repeat the same trait pairs, and no color bar is shown because every available value is printed in its cell. A grey cell labeled `failed` represents a pair without an available estimate.

Light-gray diagonal cells show each trait's observed-scale heritability, with its jackknife SE in parentheses underneath. These values come from the saved single-trait fits in the metadata-declared `h2_per_trait.tsv`, matched by trait name. They use two decimal places and retain finite estimates outside 0–1. The correlations themselves are unchanged by observed-to-liability conversion; the diagonal heritabilities specifically use the observed scale.

A diagonal labeled `failed` means no usable heritability–SE pair is available: the source or trait row may be missing, or an estimate/SE may be nonnumeric or nonfinite, or the SE negative. An SE of zero is valid. A missing heritability file does not prevent plotting the correlations. Malformed tables, missing required columns, duplicate trait rows, and unsafe declared paths instead stop plotting with an error; see [plot troubleshooting](../troubleshooting.md#plot-rg-heritability-source-is-invalid).

The figure displays estimates and uncertainty only; it does not add p-values, symbols, or multiplicity correction.

![Example genetic-correlation heatmap of scz2022, mdd2025 and adhd2019](../../assets/examples/rg-heatmap.png)

This example is read in [estimate genetic correlation](genetic-correlation.md#example-reading-an-rg-result).

### Anchor-trait genetic-correlation plot

Each point is \(r_g\) between the anchor trait and one partner trait, and each horizontal error bar spans one block-jackknife SE. The dashed grey line marks zero genetic correlation. This view is more readable than a sparse matrix when every comparison shares one anchor.

An aligned `Observed h² (SE)` text column between the partner names and correlation axis shows each partner's saved single-trait SNP heritability.
The subtitle shows the anchor's observed-scale SNP heritability and block-jackknife SE.
Both use the same source, two-decimal formatting, and `failed` convention as the heatmap diagonal.
The heritability column holds text labels, so its values do not share the correlation axis.

## Explore liability-scale SNP heritability over population prevalence

If a case-control trait's population prevalence $K$ is uncertain, convert an existing observed-scale `h2` result over a fine grid without rerunning regression:

```bash
ldsc convert-h2-scale \
  --h2-result-dir tutorial_outputs/trait_h2 \
  --samp-prev 0.50 \
  --pop-prev-range 0.01 0.20
```

The default 201-point table and figure are written to:

```text
tutorial_outputs/trait_h2/postprocessing/liability-scale/
  h2_scale_conversion.tsv
  h2_prevalence_sensitivity.png
  diagnostics/
    metadata.json
    convert-h2-scale.log
```

The curve shows liability-scale SNP heritability across assumed population prevalence, with a ribbon of one block-jackknife SE.
The prevalence values are assumptions, not estimates, and their uncertainty is not propagated.
The plot therefore describes sensitivity to $K$; it does not correct or measure uncertainty in $K$.

For one known population prevalence, exact mode does not import Matplotlib and writes only a one-row table:

```bash
ldsc convert-h2-scale \
  --h2-result-dir tutorial_outputs/trait_h2 \
  --samp-prev 0.50 \
  --pop-prev 0.10
```

This post-processing route complements the exact shortcut on regression commands.
Use `--samp-prev` and `--pop-prev` directly with `h2` or `partitioned-h2` when you already know $K$ at fit time.
For `rg`, supply one prevalence pair per input trait using its existing ordered lists or prevalence manifest.
Changing $K$ later does not require refitting; run `convert-h2-scale` on the saved `h2` result.

An exact conversion with `--overwrite` removes a stale sensitivity figure from an earlier range conversion, because exact mode has no sensitivity plot.

## Python use

Python callers receive paths plus live Matplotlib objects for limited notebook customization:

```python
from ldsc import convert_h2_scale, plot_result

plot = plot_result("tutorial_outputs/trait_h2")
plot.axes.set_title("Trait A: LD score regression diagnostic")
plot.figure.savefig(plot.path, dpi=300, bbox_inches="tight")

conversion = convert_h2_scale(
    "tutorial_outputs/trait_h2",
    samp_prev=0.50,
    pop_prev_range=(0.01, 0.20),
)
```

The CLI always uses the fixed nested destination. Python callers may pass `output_dir=` to either function, but that location is unmanaged: a later overwrite of the source result cannot find or remove it.

## Failed overwrites

If an authorized overwrite fails, inspect `RUN_FAILED.txt` in the affected output directory. It names the failed attempt, the detailed workflow log when one opened, and warns when the directory may contain incomplete or mixed artifacts. The package does not roll back a failed overwrite; files written before the failure remain, and untouched files remain as they were. A successful retry removes the marker.
