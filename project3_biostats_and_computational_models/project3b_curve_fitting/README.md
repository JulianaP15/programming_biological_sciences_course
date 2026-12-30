# Project 3b – Weibull Survival Model Curve Fitting

## Description
This project implements a **three-parameter Weibull survival model** to explore how well its parameters can be recovered under different levels of noise.  
The script simulates a ground-truth survival curve, adds controlled Gaussian noise, and compares three fitting strategies:

- **Fit with informed initial guesses**
- **Fit without initial guesses but with parameter bounds**
- **Fit without initial guesses and without bounds**

The goal is to evaluate **model stability**, **sensitivity to noise**, and the **importance of initialization and bounds** in nonlinear optimization.

---

## Features

- **Simulates a ground-truth Weibull survival curve** with time delay.
- **Adds Gaussian noise** at four noise levels to test robustness.
- **Compares three fitting strategies**:
  - With informed initial parameters
  - Without initial parameters (bounded)
  - Without initial parameters (unbounded)
- **Computes and visualizes**:
  - Fitted survival curves
  - Residual distributions
  - R² metrics
- **Automatically saves figures** (`.png`) for each noise level.
- **Exports a parameter summary** (`param_summary.csv`) containing:
  - True parameters
  - Estimated parameters
  - R² for each method

---

## Requirements

- **Python 3.8+**
- Python libraries:
  - `numpy`
  - `pandas`
  - `scipy`
  - `matplotlib`
  - `seaborn`

Install all dependencies with:

```bash
pip install numpy pandas scipy matplotlib seaborn
```

---

## Project Files

- `weibull_model_curve_fitting.py`  
  Main script that performs simulation, model fitting, plotting, and summary export.

- `survival_curves/`  
  Output directory (auto-created) containing:
  - Survival comparison plots  
  - Residual plots  

- `param_summary.csv`  
  Summary table with estimated parameters and R² values for each noise level.

---

## Model Description

The survival function used is a **three-parameter Weibull model with delay**, defined as:

$$
S(t) = \exp\left[-\left(\frac{\max(t - \text{delay},\, 0)}{\lambda}\right)^{k}\right]
$$

Where:

- `lambda` → scale (controls decay rate)  
- `k` → shape (k > 1 means increasing hazard)  
- `delay` → latency before decay begins  

This model captures scenarios with **latency**, **accelerating hazard**, and **smooth survival dynamics**.

---

## Usage

Run the script directly from a terminal:

```bash
python weibull_model_curve_fitting.py
```

The script will:

1. Simulate a true survival curve  
2. Add noisy observations  
3. Fit the model using three strategies  
4. Generate plots for each noise level  
5. Export results into `param_summary.csv`

---

## Output Files

### Figures
Stored inside the `survival_curves/` folder:

- `sigma=X curve.png`  
  Comparison of:
  - Ground-truth curve  
  - Noisy observations  
  - Fitted curves from all strategies

- `sigma=X residuals.png`  
  Residual scatterplot comparing all fitting methods.

Example (`sigma=0.15 curve.png`):

<img src="./survival_curves/sigma=0.15%20curve.png" alt="Weibull fits compared with the true curve at noise sigma 0.15" width="600">

### Summary Table
- `param_summary.csv`  
  Contains:
  - Noise level  
  - True λ, k, and delay  
  - Estimated parameters (all methods)  
  - R² values  

---

## Interpretation Highlights

These points describe the run uploaded here (`param_summary.csv`). The noise is random and no seed is fixed, so the exact values change each time the script runs.

- For σ = 0.05, 0.15, and 0.25, the **three strategies reach practically the same solution** (same R² to three decimals), so initial guesses and bounds made little difference.
- At σ = 0.50 the strategies differ: the **unbounded fit** gives an unrealistic delay (about −14 months), while both **bounded fits** stop at the lower limit set for the delay (−5 months).
- Increasing noise reduces R² (from 0.98 to 0.21) and moves the estimates away from the true values (λ from 15.6 to 26.5 in the bounded fits; true λ = 15).

---

## License

This project is distributed under the **MIT License**.

---

## Author

Juliana Patiño Gallego  
jpatinoga@unal.edu.co
