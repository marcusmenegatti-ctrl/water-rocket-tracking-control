# Water-propelled rocket: modeling and tracking control

MATLAB simulation code of the article *Modeling and Tracking Control of a Water-Propelled Rocket*
(Marcus Andre Menegatti da Costa, Alejandro Enrique Dzul López, Javier Moreno-Valenzuela and Arturo Tadeo Espinoza Fraire).
Submitted to *Applied Sciences*, MDPI, 2026.

The code contains the 6-DOF variable-mass model of the rocket (3-1-2 Euler angles), the outer PD position loop, the
inner PD, SMC and CTA pointing loops, the wind estimator, the disturbance observers, and the scripts that reproduce
the numerical results. All results are obtained in simulation; there is no experimental validation.

## Requirements

MATLAB R2024b with the Statistics and Machine Learning Toolbox (`prctile`). The Parallel Computing Toolbox is optional:
without it, `parfor` loops run serially.

## How to run

Run from the root folder of the repository:

| Script | Result |
|---|---|
| `run_open_loop` | Nominal open-loop flight |
| `run_observer_error` | Error of the disturbance observer outside the loop |
| `run_measured_wind` | Measured wind, tests (ii) and (iii) |
| `run_unmeasured_wind` | Unmeasured wind: gust, ideal information, oblique wind, estimator initialization |
| `run_monte_carlo('strong')` | Monte Carlo with strong wind (50 flights) |
| `run_monte_carlo('weak')` | Monte Carlo with weak wind and estimator initialization (50 flights) |
| `run_sensitivity` | Sensitivity to sensor noise and to the initial wind estimate |
| `pruebas_modelo` | Consistency checks of the model |

The Monte Carlo runs are long; `run_monte_carlo('strong', 1:3)` runs only the listed flights. The random seed is fixed.
The Monte Carlo results of the article are in `resultados/monte_carlo_strong.mat` and `resultados/monte_carlo_weak.mat`.

## Folders

| Folder | Content |
|---|---|
| `params` | Rocket parameters |
| `modelo` | Plant: mass and inertia, thrust, aerodynamics, dynamics, sensors, reference |
| `control` | Outer loop, inner loops, fin mixing, wind estimator, controller gains |
| `observador` | Disturbance observers |
| `pruebas` | Closed-loop simulation with servos and noise, and metrics |
| `resultados` | Controller tuning, observer bounds, and Monte Carlo data |

Comments inside the functions are in Spanish.
