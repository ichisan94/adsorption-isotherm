# Adsorption Modeling Workflow

This package fits nonlinear equilibrium isotherms to updated `Ce`-`qe` datasets and exports fitted parameters, goodness-of-fit statistics, model rankings, predictions, figures, and a reusable MATLAB workspace.

## Quick start

1. Open this folder in MATLAB.
2. Replace `data/example\_Ce\_qe.csv` with your dataset, or point `data\_file` in `config.m` to a new CSV or XLSX file.
3. Run:

```matlab
results = run\_adsorption\_modeling;
```

No manual copying of fitted values is needed. Each run refreshes the `outputs` folder.

## Input template

Required columns:

|Column|Meaning|Typical unit|
|-|-|-|
|`Ce`|Equilibrium aqueous concentration|mg L⁻¹|
|`qe`|Equilibrium adsorption capacity|mg g⁻¹|

Optional column:

|Column|Meaning|
|-|-|
|`qe\_sd`|Standard deviation of replicate `qe` values, shown as error bars|

Column names are case-insensitive. Rows with nonnumeric values, `Ce <= 0`, or `qe < 0` are excluded. Use at least five observations and four distinct `Ce` values. More points are preferable for three-parameter models and AICc comparison.

## Models included

The workflow fits the 30 distinct named formulations identified in Ahmed (2025): Henry, Hill-DeBoer, Langmuir, Freundlich, Langmuir-Freundlich Hybrid, BET, Fowler-Guggenheim, Temkin, Kiselev, Flory-Huggins, Dubinin-Radushkevich, Harkins-Jura, Hill, Halsey, Jovanovic, Elovich, Toth, Sips, Redlich-Peterson, Koble-Carrigan, Radke-Prausnitz, Khan, Jossens, Modified Langmuir-Freundlich, Weber-Van Vliet, Marczewski-Jaroniec, four-constant Fritz-Schlunder, Polanyi Potential, Baudu, and five-constant Fritz-Schlunder.

The cited paper labels forty numbered equations, but these are not forty distinct isotherms. Several numbers correspond to linearized forms, energy calculations, and other derived relations. Its Harkins-Jura discussion is also duplicated. This package therefore treats each distinct named formulation once.

Fitting is nonlinear and uses the original response scale. If Optimization Toolbox is available, the workflow uses bounded `lsqcurvefit`. Otherwise, it automatically uses bounded transformed parameters with base MATLAB `fminsearch`. Multiple randomized starting points reduce dependence on initial estimates.

The BET and Polanyi expressions treat saturation concentration, `Cs`, as a fitted parameter constrained above the largest observed `Ce`; `solubility\_mg\_L` supplies its initial estimate. Temperature-dependent models read `temperature\_K`. Update both values in `config.m` for every experiment.

Some equations in the paper contain typographical, sign, symbol, or naming inconsistencies. The code uses executable nonlinear forms consistent with the stated model family and records the model names separately. Inspect parameter plausibility and applicability limits before reporting a result. Models with fractional surface coverage are solved numerically during fitting.

## Outputs

The `outputs` folder contains:

* `model\_ranking.xlsx` and `.csv`: R², adjusted R², SSE, RMSE, AIC, AICc, BIC, ΔAICc, Akaike weight, and convergence status
* `fitted\_parameters.xlsx` and `.csv`: parameter estimates for every model
* `model\_predictions.csv`: observed and model-predicted `qe` values
* `all\_model\_fits.png` and `.fig`: combined model comparison
* `fit\_ModelName.png` and `.fig`: one figure per fitted model
* `fit\_workspace.mat`: complete fitted structures, inputs, settings, and results

The combined figure plots the best AICc model with a thicker line. Ranking uses ascending AICc, then RMSE as the tie-breaker.

## Settings to edit

Open `config.m` to change:

* input and output paths
* models to fit
* number of randomized starting points
* experimental temperature and adsorbate solubility
* image format and resolution
* best-model and secondary-model line widths

For TIFF output, set `figure\_format = 'tif'`. For vector PDF, set it to `'pdf'`.

## Recommended reporting practice

Use AICc or Akaike weights for relative model support, together with residual behavior, parameter plausibility, and mechanistic consistency. R² alone should not determine the selected model. Report the nonlinear fitting method and avoid comparing statistics from linearized and nonlinear forms as if they were equivalent.

## Extending the workflow

New models can be added inside `model\_registry` in `run\_adsorption\_modeling.m`. Each registry entry defines the model name, parameter names, prediction function, initial estimates, lower bounds, and upper bounds. Preserve positive bounds where fractional powers or logarithms require them.

## Reproducibility note

The random seed is fixed in `config.m`, so repeated runs using the same data and settings reproduce the same randomized starting points. Keep the input dataset, `config.m`, ranking table, and `fit\_workspace.mat` with each experiment record.

