# Scalar Field Superradiance in Kerr Black Holes

## Overview

This project investigates scalar field superradiance around rotating Kerr black holes using numerical methods and computational general relativity.

Superradiance is a physical phenomenon in which incident waves can extract rotational energy from a rotating black hole under specific frequency conditions.

The project numerically evaluates scalar wave amplification by solving the angular spheroidal eigenvalue problem and integrating the radial wave equation.

The analysis examines the influence of black hole spin on the amplification of scalar field modes.

## Objectives

- Investigate scalar wave propagation in Kerr spacetime.
- Calculate angular spheroidal eigenvalues.
- Numerically integrate the radial wave equation.
- Evaluate scalar wave amplification factors.
- Investigate the superradiant frequency condition.
- Compare amplification behavior across different black hole spin parameters.

## Physical Framework

**1. Kerr black hole geometry**

The model considers rotating black holes characterized by their dimensionless spin parameter.

**2. Angular eigenvalue problem**

The scalar spheroidal eigenvalue is calculated using a truncated Legendre polynomial basis and numerical matrix diagonalization.

**3. Radial wave propagation**

The radial equation is numerically integrated using the DOP853 differential equation solver, with an ingoing-wave boundary condition at the event horizon.

**4. Superradiant amplification**

The amplification factor is calculated for scalar modes with angular quantum numbers l = m = 1.

The superradiant condition is:

\[
0 < \omega < m\Omega_H
\]

where \(\Omega_H\) is the angular velocity of the black hole horizon.

## Technologies Used

- Python
- NumPy
- SciPy
- Matplotlib
- Numerical eigenvalue methods
- Differential equation integration
- Root finding
- Computational general relativity

## Simulation Parameters

| Parameter | Configuration |
|---|---|
| Black hole spins | 0.9, 0.99, 0.9999 |
| Angular mode | l = 1 |
| Azimuthal number | m = 1 |
| Field | Massless scalar field |
| Angular eigenvalue method | Legendre basis |
| Integration method | DOP853 |
| Radial boundary condition | Ingoing at horizon |

## Results

The numerical analysis demonstrates scalar wave amplification for rotating black holes.

The project investigates how amplification varies with:
- Black hole spin.
- Incident wave frequency.
- Horizon angular velocity.
- Superradiant threshold.

The generated visualization compares amplification factors across three black hole spin configurations and identifies the corresponding superradiant thresholds.

The maximum plotted amplification is approximately 0.37% for the higher-spin configurations.

## Visualization

The project generates:

```text
superradiance.png
```

The figure presents scalar amplification as a function of dimensionless frequency, with dotted vertical lines representing the superradiant thresholds.

## How to Run

Install dependencies:

```bash
pip install numpy scipy matplotlib
```

Run:

```bash
python scalar_superradiance.py
```

The program prints numerical checks and generates the amplification plot.

## Scientific Significance

This project explores the interaction between scalar fields and rotating black holes, providing a computational approach to studying black hole rotational energy extraction and wave scattering in curved spacetime.

## Limitations

- Considers scalar rather than electromagnetic or gravitational perturbations.
- Uses a finite-dimensional approximation for angular eigenvalues.
- Uses numerical radial integration over a finite computational domain.
- Does not include massive scalar field bound states or nonlinear backreaction.
- Numerical convergence and comparison with independent reference calculations are important for further validation.

## Author

Srikanth Shanmugam

**Research Areas:** General Relativity | Black Hole Physics | Computational Astrophysics
