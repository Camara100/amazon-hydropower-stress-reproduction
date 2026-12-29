# Reading the historical methods

These are adapted excerpts from the author's research programs. They expose decisions upstream of the archived outputs. File discovery, private paths, data, report writers and orchestration have been removed. Inputs previously read from the project workspace are explicit arguments. The excerpts retain historical field names and alternative branches. A branch appearing here does not imply selection for the main analysis.

| File | Inputs and interpretation |
|---|---|
| preparation.py | Monthly arrays and calendar labels, groups of daily observations indexed by plant and month, and field mappings. Inspect interpolation, gap treatments, rainfall zero handling before or after processing, monthly flow and temperature alternatives. |
| seasonality.R | Plant code, levels and logged series for fixed seasonal specifications, a temperature series for sensitivity analysis, a regression frame for diagnostics and series for integration checks. Keep level and logged inputs distinct. The seasonal operator must not log a logged series again. |
| physical_fit.py | Aligned series, monthly labels, order and control specifications, archived screening records and comparison plans. Early screening, within-stratum ranking, the robustness grid and selected regressions serve different purposes. Event omissions and drought steps are distinct. |
| uncertainty.py | Fixed coefficients and covariance matrices, response arguments, externally supplied standard normal arrays, stability and denominator masks. Inspect derivatives, parameter transformation and interval summaries. No random generator or archived normal arrays are supplied. |
| quarterly.py | Aligned quarterly observations, transformation choices, masks, leverage, collinearity and sample diagnostics. Inspect admissibility, gap-aware covariance and contrasts. Conditional associations do not identify revenue losses. |

Read the signatures and dictionary keys in each file before interpreting a block. These functions may fit models or evaluate supplied draws if called manually. They were checked statically only. They are excluded from all launch commands and have no automatic analysis entry point. The package does not reproduce the entire original data preparation, candidate search, resampling, recursive diagnostics or omission exercises. Archived values remain the basis of the operational checks.

The Python excerpts reference NumPy, SciPy and statsmodels. R excerpts refer to seasonal and an external X-13 installation, strucchange, lmtest, tseries and urca. These additional tools are outside the tested runtime specification. No third-party implementation or installation is included.
