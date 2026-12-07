# TMA4500 - Genomic prediction with gene-by-environment interactions in a wild House sparrow meta-population
#### Andreas Lindseth Pettersen, December 18th 2026

This is the repository accompanying my project thesis handed in December 18th 2026.

Gene-by-environment interactions are rarely included in models for genomic prediction for wild populations. In this project we include interaction terms in two models: the genomic animal model (GAM) and the Bayesian principal component ridge regression (BPCRR) model. Main- and interaction effects were simulated for house sparrows born on either an inner island or an outer island. Models were fitted using INLA, and they were evaluated based on variance recovery and predictive performance on the test set.

The GAM showed a good ability of recovering additive genetic effects and additive gene-by-island-type interaction effects when the simulated phenotype was continuous, but recovery and performance was poorer with a binary phenotype, or when there was a mismatch between model structure and the structure of the simulated effects. The BPCRR model did not recover interaction effects well, but predictive performance did increase over the baseline when there was interaction effects. The models were also fitted on the real natal dispersal data.

## Repository structure

```text
TMA4500/
├── README.md
├── .gitignore
├── R/
│   ├── main.R
│   ├── pipeline.R
│   ├── stage_design.R
│   ├── stage_evaluate.R
│   ├── stage_fit.R
│   ├── stage_prep.R
│   ├── stage_sim.R
│   ├── thesis_results.R
│   └── utils.R
└── config.yml
```

The most important files are:
- config.yml: Sets the configuration for the run including what models to fit, the number of birds and PCs, and so on.
- main.R: Runs the code.
- pipeline.R: Code for running the different stages of code and parallelizing the model fits.
- thesis_results.R: Code for creating figures used in the thesis. Figures are based on several runs.
The "stage"-files contain functions for the different stages that are called in the order specified in pipeline.R.

## Requirements to run the code

The data is not available, but to run the code it must be in a folder with path given in config.yml's data_path. Plink is used for quality control of genomic data, and the libraries in main.R are a requirement.

## Reproducability

The simulation experiments presented in the thesis can be reproduced by adjusting parameters in config.yml. The parameters to vary are listed in config.yml.
