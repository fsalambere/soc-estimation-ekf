# State-of-Charge Estimation of a Li-ion Cell with an Extended Kalman Filter

**Robustness to model errors and observability analysis (NMC vs LFP)**

Author: **Farida Djelika Salambéré**, Electromechanical Engineering student (Mechatronics), ESPRIT, Tunisia
Personal project, December 2026, MATLAB R2022b (no toolbox required)

---

## Summary

An Extended Kalman Filter (EKF) estimates the state of charge (SoC) of a simulated Li-ion cell with **0.10 % RMS error**, versus **40.7 %** for Coulomb counting started from a wrong initial SoC. Starting from an estimated SoC of 50 % while the true SoC is 90 %, the EKF converges in **1 s**.

The project studies three questions:

1. How the filter works internally and how its tuning (P, Q, R) affects convergence.
2. How robust it is to errors in the model parameters (R0, R1, capacity).
3. How its accuracy is linked to the **observability** of the SoC, comparing an NMC cell and an LFP cell.

## Key results

| Scenario | EKF RMS error | EKF max error |
| --- | --- | --- |
| Reference (exact model, NMC) | 0.10 % | 1.23 % |
| Current sensor bias of 200 mA \* | 0.52 % | 1.35 % |
| Process noise Q set too low (overconfident filter) \* | 4.61 % | 9.09 % |
| R0, R1 and capacity all 20 % wrong (NMC) | 1.44 % | 3.50 % |
| Exact model, LFP cell \* | 0.18 % | 3.28 % |
| R0, R1 and capacity all 20 % wrong (LFP) | 3.90 % | 8.33 % |

\* Obtained with the first version of the script, before the fix of the OCV slope at the 0 % and 100 % bounds. On the scenarios re-run with the final version, the EKF RMS error changed by at most 0.02 point.

Main findings:

- **The EKF error stays bounded** under a current sensor bias, while Coulomb counting drifts without limit.
- **An overconfident filter diverges**: if the process noise Q is too small, the gain vanishes and the filter ignores the voltage measurements.
- **Tuning cannot fix a wrong model**: errors on R0, R1 and capacity add up (1.51 % expected, 1.44 % measured), and raising Q only trades smoothness for reactivity.
- **The slope of the OCV curve sets the observability of the SoC.** With the same current profile and the same parameter errors, the LFP cell (flat OCV plateau) gives an error **2.7 times larger** than the NMC cell. Once the SoC enters the plateau, the observability index drops by a factor of 10 and the error starts to accumulate.

## Figures

**Reference case**: the EKF (blue) reaches the true SoC (black) within seconds, while Coulomb counting (red) keeps a 40-point error.

![Reference case](figures/fig1_reference.png)

**Overconfident filter (Q too small + 200 mA bias)**: the EKF error drifts steadily up to 9 %.

![Test C](figures/fig2_testC.png)

**LFP cell with a 20 % model error**: when the observability index (blue) collapses around 70 min, the EKF error (orange) starts to grow.

![LFP observability](figures/fig3_lfp_observabilite.png)

## Model

First-order Thevenin equivalent circuit (1RC), current positive on discharge:

```
V_bat = OCV(SoC) - V1 - R0*I
V1[k+1]  = a*V1[k] + R1*(1-a)*I[k],    a = exp(-dt/(R1*C1))
SoC[k+1] = SoC[k] - dt*I[k]/(3600*Q)
```

The state is `x = [SoC, V1]`. The dynamics are linear; the output is nonlinear through the OCV curve, which is why an **extended** Kalman filter is needed. The RC branch is discretized exactly (zero-order hold on the current).

Observability of the linearized system:

```
O = [H ; H*F] = [h, -1 ; h, -a],    det(O) = h*(1 - a),    h = dOCV/dSoC
```

The SoC becomes unobservable where the OCV curve is flat (h -> 0).

## How to run

1. Open MATLAB (tested on R2022b; `yline` and `exportgraphics` need R2020a or later).
2. Run `src/soc_ekf_demo.m`.
3. The script prints the convergence time and error metrics, and saves two figures.

Parameters to experiment with (all at the top of the corresponding sections):

| Variable | Role |
| --- | --- |
| `soc0_est` | Initial SoC guess of the estimators |
| `biais_I` | Bias of the current sensor [A] |
| `fQ`, `fR0`, `fR1` | Error factors on the parameters used by the EKF (1.0 = exact model) |
| `Qk`, `Rk` | Process and measurement noise covariances of the EKF |
| `cellule` | Cell chemistry: `'NMC'` (default) or `'LFP'` |

## Repository structure

```
src/        MATLAB script (simulation, Coulomb counting, EKF, metrics, observability)
figures/    Result figures
report/     Full project report (French)
```

## Limitations and next steps

- Simulated data only, with a single random seed: next step is validation on public datasets (CALCE, NASA, Panasonic 18650PF) after parameter identification.
- The EKF shares the exact structure of the simulated cell, so the results are optimistic.
- Planned extensions: joint estimation of R0 and capacity (state of health), Unscented Kalman Filter, 2RC model, OCV hysteresis for LFP cells, embedded implementation on a microcontroller.
