# addGradient

```matlab
Jac = addGradient(Jac, x, grad)
```

## Purpose

`addGradient` adds one input's contribution to a function's Jacobian. It applies the chain rule so the Jacobian ends up in terms of the **root design variables**, not just the immediate inputs.

If `x` is a `DesignVariable`, the function:

1. Calls `grad()` to get the partial derivatives of the output with respect to `x`.
2. Arranges them into a sparse matrix (output elements × elements of `x`).
3. Multiplies by `x.Jac` (the Jacobian of `x` with respect to the root design variables).
4. Adds the result to `Jac`.

If `x` is **not** a `DesignVariable` (a plain constant), nothing is added and `Jac` is returned unchanged.

## Inputs

| Name | Description |
|------|-------------|
| `Jac` | Jacobian accumulated so far. Pass `[]` for the first call; it is initialized to an all-zero sparse matrix of size `Nout × x.rootLen`. |
| `x` | One input to the function. Only used if it is a `DesignVariable` (needs `.value`, `.Jac`, and `.rootLen`). |
| `grad` | Function handle with no arguments that returns the partial derivative of the output with respect to `x`. It is only called if `x` is a `DesignVariable`, so no work is wasted on constants. |

**Shape of `grad()`:** it returns an array shaped like the output. In any dimension where `x` and the output have the same size, entry `k` of `x` uses index `k` of the output. In any dimension where they differ (for example, `x` is a scalar but the output is an array), the derivative is applied across the whole output dimension.

## Output

| Name | Description |
|------|-------------|
| `Jac` | Sparse matrix of size `Nout × x.rootLen`: the input `Jac` plus this input's contribution. |

## Relationship to `unif_infinite.m`

`unif_infinite.m` (`infinite_auto_optimized_unif`) is the main user of `addGradient`. It computes the model output `T0hat` and its Jacobian `Jac` with respect to the design variables.

- Each input (`Kf11i`, `lnCfi`, `fi`, `ui`, ...) may be a `DesignVariable` or a plain number. `get_val` pulls out the numeric value for computing `T0hat`.
- At the end of the main function, `Jac` starts as `[]` and `addGradient` is called once per input:

  ```matlab
  Jac = [];
  Jac = addGradient(Jac, Kf11i, @get_grad_Kf11);
  Jac = addGradient(Jac, Kf12i, @get_grad_Kf12);
  % ... one call for each of the 28 inputs
  Jac = addGradient(Jac, vi, @get_grad_v);
  ```

- Each `get_grad_*` is a local function in `unif_infinite.m` holding the symbolic derivative of `T0hat` with respect to that one input. It is passed as a handle so it only runs when the input is actually a `DesignVariable`.
- Because `addGradient` adds to `Jac` each time, the final `Jac` is the sum of every design variable's contribution.
