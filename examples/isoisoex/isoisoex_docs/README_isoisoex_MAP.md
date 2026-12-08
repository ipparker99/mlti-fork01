# isoisoex_MAP

```matlab
isoisoex_MAP(trialNum, x0, options)
```

## What it does

`isoisoex_MAP` finds the **MAP (maximum a posteriori) estimate** of the thermal model parameters for one trial of the iso/iso example. It searches for the parameter values that best explain the measured phase data while staying consistent with the prior beliefs about those parameters.

In short:

1. Load the measured data for the chosen trial.
2. Find a good starting point (a "warm start") if one isn't supplied.
3. Optimize all parameters together.
4. Check the answer. If it isn't a clean optimum, restart from where it ended.
5. Save the results to disk.

The function returns nothing. Everything is written to `.mat` files.

## Inputs

| Name | Description |
|------|-------------|
| `trialNum` | Which trial to fit. Selects `data.mu{trialNum}` and `data.kappa_mu{trialNum}` from `isoisoex_data_stats.mat`. |
| `x0` | *(optional)* Starting parameter vector (34 values). If omitted or empty, a starting point is built by the warm start below. |
| `options` | *(optional)* `fminunc` options. Default: quasi-Newton, max 100 iterations, 1e-10 tolerances, analytic gradient, iterative display. |

## Parameters being estimated

All parameters are in log form (`ln...`), packed into one 34-element vector `x`:

| Indices | Parameter | Notes |
|---------|-----------|-------|
| 1–7 | `lnkf` | one value per temperature |
| 8–14 | `lnCf` | one value per temperature |
| 15 | `lnhf` | single value |
| 16–22 | `lnks` | one value per temperature |
| 23–29 | `lnCs` | one value per temperature |
| 30 | `lnkappaT` | single value |
| 31–34 | `lnell` | length scales for the priors on `lnkf`, `lnCf`, `lnks`, `lnCs` |

(`f` and `s` appear to be the two materials in the model, with `k` the conductivity and `C` the heat capacity; this is my reading of the code, so adjust if needed.)

## How the posterior is built (`nl_posterior`)

The function minimizes the **negative log posterior**, which is the sum of:

- **Priors:**
  - `lnhf`, `lnkappaT` and `lnell` get simple normal priors.
  - `lnkf`, `lnCf`, `lnks` and `lnCs` get a smoothness prior across temperature (a Gaussian process with an RBF kernel). This ties neighboring temperatures together. The `lnell` values set how smooth the curves are.
  - Prior means and widths come from `isoisoex_constants.mat`.
- **Likelihood:** The `ForwardModel("iso","iso")` predicts the surface temperature response, and its phase is compared to the measured phase (`nll_phase`), weighted by the data uncertainty.

## Steps in detail

### 1. Warm start (only if `x0` isn't given)

The full problem is hard to solve from a random start, so it is built up in stages:

1. **Sample** an initial guess from the priors.
2. **Fit each temperature on its own** (6 parameters each, with `lnell` held fixed), with no smoothness coupling between temperatures.
3. **Fit `lnell` alone**, holding the other parameters at the values from step 2. Single-value parameters (`lnhf`, `lnkappaT`) use the average across temperatures.
4. Save the warm-start results, then use them as `x0`.

### 2. Full optimization

All 34 parameters are fit together with `fminunc`. `checkGradients` is run first to compare the analytic and finite-difference gradients.

### 3. Hessian

If the optimizer converged (`exitflag >= 1`), the Hessian is computed with central differences (step `1e-4`). Otherwise it is set to `NaN`.

### 4. Automatic restart

The function calls itself again, starting from the latest `x`, if the result is not clean and the optimizer made progress (`x ~= x0`). A result is "not clean" if any of these hold:

- the Hessian is `NaN`
- the Hessian has a negative eigenvalue (not a true minimum)
- the largest gradient entry is above 1
- `exitflag < 1`

It stops when the result is clean or the optimizer can no longer move.

## Outputs (saved files)

| Location | Contents |
|----------|----------|
| `checkpoints/isoisoex_MAP_results_<trial>_<timestamp>.mat` | A timestamped copy of every run, kept as history. |
| `results/isoisoex_MAP_results_<trial>.mat` | The latest result for the trial (overwritten each time). |
| `checkpoints/isoisoex_MAP_results_warm_start_<trial>_<timestamp>.mat` | Warm-start results (only when a warm start was run). |

The main files contain `x0`, `x` (the MAP estimate), `err` (gradient check), `fval`, `exitflag`, `output`, `grad` and `hessian`. The warm-start files also hold the per-temperature (`*_ind`) and `lnell` results.

## Dependencies

- Data files: `isoisoex_data_stats.mat`, `isoisoex_constants.mat`
- Functions: `ForwardModel`, `RBFKernel`, `nln`, `nl_mvn_cov`, `nll_phase`, `sum_nl_probs`, `format4optim`, `central_diff_hessian`, `get_val`, `phase`
