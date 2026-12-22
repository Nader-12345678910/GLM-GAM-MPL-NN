GLM-GAM-MPL-NN
Reproducible R simulation suite comparing Generalized Linear Models (GLM), Generalized Additive Models (GAM), and neural network extensions (GLM-NN / multinomial nnet) across seven outcome families and three data-generating processes (DGPs):
•	Families: binary, gaussian, poisson, nb (negative binomial), gamma, ordinal, multinom
•	DGPs: 3 design regimes (linear/additive, smooth nonlinear, and interaction)
•	Sample sizes & grids: n = 1000 (40 reps, 840 cells) and n = 250 (30 reps, 630 cells)
Requirements
•	R with packages: mgcv, nnet, MASS
Quick Usage
Command Line (Rscript)
# Gradient check
Rscript reproduce_sim_all-v2.R gradcheck

# Full reproduction (defaults to DEFAULT_OUT_DIR unless a folder is passed)
Rscript reproduce_sim_all-v2.R reproduce /path/to/output_dir

# Resumable driver
Rscript reproduce_sim_all-v2.R driver 1000 40 1000000 /path/to/output_dir/sim_n1000.csv
