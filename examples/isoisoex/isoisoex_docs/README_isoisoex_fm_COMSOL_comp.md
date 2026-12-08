# isoisoex_fm_COMSOL_comp.m

## What it does

This script is a **validation check**. It runs the analytical `ForwardModel` for a gold film on a YSZ substrate and plots the result next to a COMSOL finite-element simulation of the same setup. If the two curves line up, the forward model is behaving correctly.

It is a standalone script (not a function). Run it and it produces one figure. Nothing is saved or returned.

## What the script does, step by step

1. **Set up the material properties.** Using the temperature `T = 500`, it loads `true_params.mat` and evaluates the polynomial fits for the gold film and the YSZ substrate:
   - thermal conductivity `k`
   - volumetric heat capacity `C` (specific heat × density)
   - the film's `alpha` and `h` constants

   All values are converted to log form (`lnkf`, `lnCf`, ...), which is what the model expects.

2. **Set up the experiment.**
   - Heating spot size `sx = sy = 2` and power `P = 1000`.
   - Five heating frequencies, `10^-5` to `10^-1` (labeled on the plot as 10 Hz to 100 kHz, so the code's unit appears to be MHz).
   - Reflectance and thermal-resistance terms are switched off (`logitR = -inf`, `lnRth = -inf`). The phase does not depend on `R`, and the comparison is set up without an interface resistance.

3. **Choose the numerical grid.**
   - It computes each material's thermal diffusion length at each frequency.
   - It uses that to pick the size of the simulation window (`x_max`, at least 100) for the inverse FFT, with `Nx = 160` grid points.

4. **Pick where to measure.** 101 probe points along the line `x = y`, from 0 to 30 microns. The plots use each point's distance from the heating center.

5. **Run the forward model.** `ForwardModel("iso", "iso", true)` means an isotropic film, an isotropic substrate, and an infinitely thick substrate. `fm.solve(...)` returns `T0tilde`, the complex surface temperature at each probe point and frequency.

6. **Compare with COMSOL.** It loads `isoisoex_COMSOL_output.mat` and plots both results.

## The figure

Two stacked plots against distance from the heating center (microns):

| Panel | Shows |
|-------|-------|
| Top | **Phase lag** (radians), unwrapped |
| Bottom | **Amplitude** (K), log scale |

- Solid lines are COMSOL and dashed lines are the forward model.
- Each curve is one frequency, labeled on the right edge of the plot.
- Vertical lines mark 5, 10 and 20 microns.
- The forward-model amplitude is multiplied by 2 (`2*abs(T0tilde)`) before plotting. This is presumably a convention difference between the model and COMSOL, so confirm it matches your intent.

## Relationship to `ForwardModel`

The script calls `ForwardModel` only once, to compute the surface temperature. Inside `solve`, the model computes the response in Fourier space, inverse-transforms it to real space, and interpolates it onto the probe points.

Here all inputs are plain numbers, not `DesignVariable` objects. So no Jacobian or gradient is computed, which is all this check needs.

## Dependencies

- Data files: `true_params.mat`, `isoisoex_COMSOL_output.mat`
- Code: `ForwardModel` (and its helpers, e.g. `IsotropyEnum`, `interpolate`), `get_val`
