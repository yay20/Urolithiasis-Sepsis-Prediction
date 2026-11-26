# Dynamic Prediction Model for Sepsis in Urolithiasis Patients

This repository contains R analysis scripts associated with the study:

> **Dynamic Prediction Model for Sepsis in Urolithiasis Using Routine Clinical Parameters: A Large-scale Multi-center Cohort Study**

## 1. Overview

The model was developed using a multi-center cohort of **>100,000 patients**. It utilizes **Restricted Cubic Splines (RCS)** to capture non-linear relationships between **22 routine clinical parameters** (e.g., Blood Routine, Biochemistry) and the risk of sepsis.

## 2. Repository Contents

The `code/` folder contains:

- `01_variable_selection_model_construction.R`: Predictor preprocessing, Elastic Net variable selection, Cox model construction, and predictor association analysis.
- `02_model_evaluation.R`: Discrimination, calibration, classification metrics, and missingness sensitivity analysis.
- `03_model_evaluation.R`: Risk stratification, Kaplan–Meier survival analysis, and decision curve analysis.

## 3. Privacy & Data Availability Statement

Patient-level clinical data are **not publicly available** due to privacy and data-access restrictions and are not included in this repository. Please refer to the article’s Data Availability statement for further information.
