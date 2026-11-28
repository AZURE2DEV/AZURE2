# Energy uncertainties of the data points (x errors) — SYNTHETIC data

A small project whose data carry an energy uncertainty per point, shown with the option off and on.  The data are
**synthetic** (made by `generate.py`, not a measurement): test project T1's 12C(p,γ)13N capture to the ground state
across the 1/2⁺ level at E_x = 2.365 MeV (Γ_p = 33 keV, Γ_γ0 = 0.45 eV; `tests/upgrade/T1/README.md`), 40 points
between E_lab = 0.38 and 0.54 MeV.  Each point's true beam energy is scattered about its nominal one by a Gaussian of
σ_E = 2 keV (lab), point to point and uncorrelated; the value is the model there with 4 % noise.  The data file gives
the nominal energy and σ_E in a fifth column.  Free: the level's energy, Γ_p and Γ_γ0; every other level is fixed.

| project | x errors | calculate: χ²/N | fit (`--use-gradient`): χ²/N | Γ_p (keV), fit | error of g_p (MeV^1/2) |
|---|---|---|---|---|---|
| `x_errors_off.azr` | none (the column is not read) | 135.2/40 | 120.6/40 | 33.37 | 0.056 |
| `x_errors_synthetic.azr` | `energy_error column` | 25.7/40 | 23.2/40 (2 passes) | 32.89 | 0.092 |

Without the option the fit sees scatter it cannot explain (χ²/N = 3) and quotes errors too small for it; with it each
point is weighted by sqrt(dy² + V_x), V_x the variance of the model over σ_E, and the errors grow where the slope is
steep.  The method is the effective variance (J. Orear, "Least squares when both variables have uncertainties",
Am. J. Phys. 50, 912 (1982), doi:10.1119/1.12972; erratum Am. J. Phys. 52, 278 (1984), doi:10.1119/1.13941),
with V_x by a three-point rule; what it does and does not do: user guide "Energy uncertainties of the data"
(`docs/source/user_guide/x_errors.rst`).

```bash
cd examples/x_errors_synthetic
AZURE2 calculate x_errors_off.azr        # without x errors
AZURE2 calculate x_errors_synthetic.azr  # with them: AZUREOut rows gain sigma_E, sqrt(V_x), the effective error
AZURE2 fit --use-gradient x_errors_synthetic.azr
```

`python3 generate.py` remakes the data file and both projects (fixed seed; numbers above from that file).
