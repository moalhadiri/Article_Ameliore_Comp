# Article_Ameliore_Comp

Numerical campaigns accompanying *Efficiency and robustness analysis of
L-scheme method for two and three-dimensional Richards-type models in deformable
porous media* by A. Moelevou, J. Koko and S. Kane (Computational Geosciences).

## Campaigns

- [choice_of_L/](choice_of_L/README.md): choice of the stabilization parameter
  for the L-scheme on swelling clay (Section 5.5.1), implemented in MATLAB.
- [dry_soil/](dry_soil/README.md): dry-soil comparison of the L-scheme, Picard,
  modified schemes and Newton (Sections 5.5.2 and 5.5.3), implemented in MATLAB
  and Python.

Each campaign README describes its test case, settings, scripts and execution
commands. Run MATLAB commands from the corresponding `matlab/` directory and
Python commands from `dry_soil/python/`.

## Verification

The [dry-soil verification instructions](dry_soil/README.md#verification-before-running-a-campaign)
give the commands, error measures and interpretation of the Jacobian checks.
They also document the unresolved discrepancy in the `D` component diagnostic
of `check_parts.py`.

For the choice-of-L campaign, run `campaign_L('check')` from
`choice_of_L/matlab/` before launching simulations. That campaign has not been
rerun as part of this documentation update.

## Simulation output

Generated `results/` directories, MATLAB `.mat` files and Slurm output are
excluded from version control. Existing result files may be present in a local
working copy; they are not included in this repository's initial commit.
