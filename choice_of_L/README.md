# Choice of L for the L-scheme on a swelling clay (Section 5.5.1)

MATLAB code of the campaign on the choice of the stabilization parameter
`L` of the L-scheme, for the swelling clay of the paper (Braudeau model,
Table 6), in the unit cube.

## Test case

- Initially saturated clay (`psi = 0`) with a dry spherical inclusion and a
  crack (`uex.m`, case 4): `psi` lies between -12.75 cm and 0 cm.
- `psi = -5` cm on the face `z = 0`; natural boundary condition elsewhere.
- `f = 0`, final time `T = 0.5`.
- Four constant values of `L`: 0.007, 0.008, 0.009 and 0.013512 = sup(theta').
- Spatial study: `h = 1/4, 1/8, 1/16, 1/32, 1/64` with `tau = 0.02`.
  Temporal study: `tau = 0.1, 0.05, 0.025, 0.0125` with `h = 1/32`.
  In all, 36 runs.

## Solver

Each time step is solved by the L-scheme of Algorithm 1 (linearized volume
term), `solve_Lscheme.m`:

- stopping test on the relative increment in the mass-matrix norm, `1e-5`,
  at most 1000 iterations;
- a step is accepted only if the normalized nonlinear residual
  (`nonlinear_residual.m`) is below `1e-4`;
- GMRES (tolerance `1e-6`, restart 500, at most 500 iterations), with an
  ILUTP preconditioner (drop tolerance `1e-3`, AMD ordering) rebuilt every
  three iterations. If the residual of the unpreconditioned system is still
  above `1e-5`, GMRES is called again with a smaller tolerance, within the
  same budget (`gmres_ilu_verifie.m`);
- the condition number is estimated by `condest` before preconditioning, at
  the first iteration of each step.

Every run uses one core. The cluster only runs the independent simulations
side by side.

## Files

| File | Role |
|---|---|
| `campaign_L.m` | runs one case, the checks, or the summary of the 36 runs |
| `campaign_settings.m` | values of `L`, tolerances, GMRES and ILU settings |
| `solve_Lscheme.m` | one time step of the L-scheme with GMRES/ILUTP |
| `initial_condition.m` | initial head and Dirichlet nodes |
| `nonlinear_residual.m` | residual used to accept a time step |
| `gmres_ilu_verifie.m` | GMRES with a check on the true residual |
| `check_campaign.m`, `check_gmres_refinement.m` | quick checks before the campaign |
| `run_cluster_slurm.sh`, `submit_campaign.sh` | Slurm job array (36 tasks) |
| `parametre.m`, `theta_vg.m`, `kh.m`, `e.m`, `g1.m`, ... | constitutive laws of the clay and metric factors |
| `kpde3d*.m` | P1 finite elements in 3D (mesh, mass, stiffness, right-hand side) |
| `a0.m` ... `a5.m` | coefficients of the discrete operators |

## Running

On a workstation, one run (here `L = 0.007`, `h = 1/8`):

```matlab
setenv('HPC_RUN_ID','test'); setenv('HPC_L_INDEX','1'); setenv('HPC_CASE_INDEX','2');
campaign_L('spatial')
```

Before the campaign, `campaign_L('check')` runs short checks on a coarse mesh.

On a Slurm cluster, edit the partition (and the account, if needed) in
`run_cluster_slurm.sh`, then

```bash
HPC_PARTITIONS=your_partition ./submit_campaign.sh
```

Each run writes `result.mat`, `time_steps.csv`, the solutions at
`t = 0, 0.1, ..., 0.5` and the iteration history of every step in
`results/campaign_<id>/L_<value>/<study>/<case>/`. `campaign_L('summary')`
writes `summary.csv`. The run `h = 1/64` (270 400 unknowns) needs a large
memory and several hours.

## Results reported in the paper

All 36 runs reach `T = 0.5`. Mean number of L-scheme iterations per time
step:

| L | spatial study | temporal study |
|---|---|---|
| 0.007 | 15.7 - 16.1 | 15.4 - 16.3 |
| 0.008 | 18.0 - 18.3 | 17.7 - 18.4 |
| 0.009 | 20.0 - 20.5 | 19.8 - 20.7 |
| 0.013512 | 29.1 - 29.7 | 28.6 - 30.2 |

## Note

This is the code of the campaign whose results are reported in the paper.
Comments, messages and file names have been translated into English and
some diagnostic outputs have been removed; the numerical steps are
unchanged.
