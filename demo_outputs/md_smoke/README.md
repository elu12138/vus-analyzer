# Tier 2 MD technical smoke (NOT a biological result)

This run used the pre-wrapper `_run_one` + `TrajectoryAnalyzer` path on the TP53 R175H probe models.
It is a technical validation that OpenMM explicit-solvent integration + mdtraj analysis work.

- production per system: 0.0005 ns (500 fs), 2 fs timestep
- NVT 0.1 ps (50 steps), NPT 0.1 ps (50 steps)
- minimization: 500 iterations
- solvent: TIP3P, 0.15 M NaCl, dodecahedron, padding 0.5 nm
- WT: 226002 atoms, dynamics 50.521 s; Mut: 225477 atoms, dynamics 48.07 s
- total wrapper elapsed including solvation/minimization: 633.3 s (10.6 min)
- DCD: 10 frames each; local RMSD mean WT 0.00423 nm, Mut 0.00405 nm
- mean target-associated H-bonds/frame: WT 5.5, Mut 0.4 (single replicate, meaningless at this length)

The zero-ish time scale means none of these dynamic numbers can support a biological claim.
Extrapolating measured CPU throughput, a 5 ns production run is days per system at this size.
