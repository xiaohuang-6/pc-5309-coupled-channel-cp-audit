# PC-5309. First-principles lattice QCD calculation of multi-hadron charm weak decay amplitudes and CP violation

Coupled pion/kaon final-state interaction control with a source in the first channel. Vary rescattering and compare integrated source norms. No short-distance weak phases or lattice amplitudes.

Dimensionless two-channel K matrix Kij = cij + gi gj/(m−E), phase spaces k1^(2l+1) and k2 with shifted threshold d. Model array is [m,d,g1,g2,c11,c22,c12,l]. Solve the cleared determinant on four momentum-sign branches. Report [sign1,sign2,Re E,Im E,residual]. Verify scattering unitarity above both thresholds. Reject canceled poles, and identify physical sheets using Im k in each channel. The 40-step paths are synthetic tests of numerical pole tracking, without QCD input or physical mass calibration.

See run.sbatch for all parameters. Each task writes results_<index>.json with separate Slurm logs. Check convergence and run length before using any estimates. These are exploratory calculations.
