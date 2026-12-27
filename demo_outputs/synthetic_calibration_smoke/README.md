# SYNTHETIC calibration smoke — NOT real-world performance

This folder comes from randomly generated features (seed 7; 240 rows; 40 synthetic genes).
It exists only to show that `scripts/calibrate_weights.py` produces gene-grouped OOF metrics,
ROC/PR/calibration plots and a portable YAML. The numbers are meaningless for biology.
Do NOT use the associated synthetic weights for inference.
For real work, run the ClinVar builder -> batch feature extraction -> calibration scripts.
