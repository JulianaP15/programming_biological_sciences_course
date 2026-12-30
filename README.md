# Programming for Biological Sciences – Course Projects

This repository contains my assignments and projects from the **Programming for Biological Sciences** course (Universidad Nacional de Colombia, 2025-2).  
Each folder corresponds to a project where I apply Python to biological data or to simple biological models.

---

## 📂 Projects included

1. **[Project 1 – dbSNP Summary Parser](./project1_dbsnp_summary_parser/)**  
   Read and process dbSNP summary files and transform them into tabular format.

2. **[Project 2 – METABRIC Descriptive Analysis](./project2_METABRIC_descriptive_analysis/)**  
   Exploratory analysis of the METABRIC breast cancer dataset, linking molecular subtype classifications (PAM50 and 3-gene) with patient age, survival, and therapies.  
   Generates multiple figures automatically (histograms, violin plots, bar charts, heatmaps, and scatterplots).

3. **[Project 3 – Biostatistics and Computational Models](./project3_biostats_and_computational_models/)**
   - **[3a – Kaplan–Meier and Log-Rank Replication](./project3_biostats_and_computational_models/project3a_statistical_analysis_replication/)**  
     Replicates one survival analysis from a published study: computes a 13-gene risk score using the published Cox coefficients and compares high- vs low-risk patients in GSE14520 (hepatocellular carcinoma).
   - **[3b – Weibull Curve Fitting](./project3_biostats_and_computational_models/project3b_curve_fitting/)**  
     Fits a three-parameter Weibull survival model to simulated data with different levels of noise.
   - **[3c – Stem Cell Dynamic Model](./project3_biostats_and_computational_models/project3c_dynamic_model/)**  
     Simulates stem, progenitor, and differentiated cell populations with a simple ODE model.

---

## 📊 Example output

Kaplan–Meier curves from Project 3a (GSE14520, 221 patients):

<img src="./project3_biostats_and_computational_models/project3a_statistical_analysis_replication/km_GSE14520_replicated.png" alt="Kaplan-Meier curves for high- and low-risk groups in GSE14520" width="600">

---

## 🎯 Learning goals
- Practice Python applied to biological data.  
- Learn to process both **structured and unstructured** bioinformatics data.
- Develop skills in **data visualization** and **scientific figure generation**.
- Use libraries for **data analysis and visualization** (`pandas`, `NumPy`, `SciPy`, `lifelines`, `matplotlib`, `seaborn`).  

---

## 📫 Contact
👩‍🔬 Author: Juliana Patiño Gallego
📧 Academic email: jpatinoga@unal.edu.co
