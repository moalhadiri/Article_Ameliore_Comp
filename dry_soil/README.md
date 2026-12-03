# Dry soil test: comparison of linearization schemes

Code for Sections 5.5.2 and 5.5.3 of the paper *Efficiency and robustness analysis of
L-scheme method for two and three-dimensional Richards-type models in deformable porous
media* (A. Moelevou, J. Koko, S. Kane, Computational Geosciences).

The test is a dry swelling clay (pressure head -100 cm) in the unit cube, with a wet
spherical inclusion (-1 cm at the centre), Dirichlet condition -100 cm on the six faces,
final time T = 0.5 h. The problem is discretized by P1 finite elements on a uniform
tetrahedral mesh and by the implicit Euler scheme. Each time step is solved by one of the
following methods, all applied to the same discrete problem:

| Method                | MATLAB call                        | Python call            |
|-----------------------|------------------------------------|------------------------|
| L-scheme (constant L) | `solveSolSec`, mode `'L'`, L > 0    | `run(nx,tau,'L',L)`    |
| Picard (L = 0)        | `solveSolSec`, mode `'L'`, L = 0    | `run(nx,tau,'L',0)`    |
| modified L-scheme     | `solveSolSec`, mode `'MS'`, M > 0   | `run(nx,tau,'MS',M)`   |
| modified Picard       | `solveSolSec`, mode `'MS'`, M = 0   | `run(nx,tau,'MS',0)`   |
| Newton                | `solveNewtonSec`                    | `run(nx,tau,'N',0)`    |

`nx` is the number of nodes per direction (h = 1/(nx-1)).

## Folders

- `matlab/` : MATLAB code (tested with R2026a).
  - `solveSolSec.m` : L-scheme, Picard, modified L-scheme and modified Picard.
  - `residu_sec.m`, `jacobienne_sec.m`, `solveNewtonSec.m` : residual of the implicit Euler
    step, its exact Jacobian, and Newton's method.
  - `verifier_jacobienne.m` : checks the Jacobian against finite differences.
  - `campagne_sol_sec.m` : L-scheme and modified L-scheme campaign (spatial and temporal studies).
  - `campagne_sol_sec_comparaison.m` : Newton, Picard and modified Picard; Picard threshold test.
  - `tableaux_sol_sec_comparaison.m` : builds the tables from the result files.
  - `run_cluster_slurm.sh` : Slurm job array used on the cluster (one run per task).
  - `kpde3d*.m`, `a0.m` ... `a5.m`, `theta_vg.m`, `kh*.m`, `e*.m`, `g*.m`, ... : mesh,
    finite element assembly and constitutive laws (van Genuchten--Mualem, Braudeau
    shrinkage curve).
- `python/` : Python transcription of the same algorithms (NumPy/SciPy). It was used for
  the runs with h <= 1/32 of Newton's method, the Picard scheme and the modified Picard
  scheme, for the Picard threshold test (Table 13) and for the common residual criterion
  (Table 12).
  - `lmod.py` : mesh, assembly, constitutive laws, L-scheme and modified L-scheme.
  - `newton.py` : residual, exact Jacobian and Newton step.
  - `run_cmp.py` : `run(nx, tau, method, parameter)` runs one simulation.
  - `run_*.py`, `picard_tau.py`, `resstop.py`, `residus.py` : the scripts used for the
    tables of the paper.
  - `check_jac.py` : compares the complete Jacobian with central finite differences
    of the residual on a small mesh.
  - `check_parts.py` : diagnostic comparisons for the individual `theta`, `Rp`, `D`
    and `a5` contributions; see the limitation below before interpreting its output.
  - `results/` : local results of these runs (JSON), excluded from version control.

## Running

MATLAB, from the folder `matlab/`:

```matlab
verifier_jacobienne(5)              % check before running the campaigns
campagne_sol_sec('spatiale')        % L-scheme and modified L-scheme, tau = 0.02 h
campagne_sol_sec_comparaison(1)     % one run of the comparison plan (1 to 64)
tableaux_sol_sec_comparaison        % tables from the result files
```

On a Slurm cluster: `sbatch --array=1-64 run_cluster_slurm.sh` (adapt the partition,
account and MATLAB executable to your cluster).

Python (3.10 or later, NumPy and SciPy):

```python
from run_cmp import run
r = run(5, 0.02, 'N', 0)      # Newton, h = 1/4: about 2.8 iterations per step
r = run(5, 0.02, 'MS', 0.01)  # modified L-scheme, M = 0.01
print(r['ok'], r['avg'])
```

## Verification before running a campaign

These scripts check derivatives on a small mesh (`nx = 5`). They do not run the
full dry-soil campaign or establish spatial or temporal convergence.

### MATLAB

From `dry_soil/matlab/`, run:

```matlab
erreur = verifier_jacobienne(5);
```

The function compares `jacobienne_sec` with central finite differences of
`residu_sec` and returns the relative error
`max(abs(J - Jfd)) / max(abs(Jfd))`, with the maxima taken over all matrix entries.
Its source comments expect an error of about `1e-8` or less. It issues a warning
when the error exceeds `1e-6`; investigate that warning before running the Newton
campaign. This is a warning, not an assertion that stops MATLAB automatically.

### Python

Use Python 3.10 or later with NumPy and SciPy installed. From `dry_soil/python/`,
run the two standalone scripts:

```sh
python -B check_jac.py
python -B check_parts.py
```

If Python is available under another command or executable path, substitute it
for `python`. The `-B` option avoids writing bytecode cache files.

`check_jac.py` prints `rel err Jacobian:` followed by the same relative-error
measure as the MATLAB check. It uses `nx = 5`, a time step of `0.02 h`, and a
reproducible perturbed pressure field. A local run with Python 3.13.15, NumPy
2.5.3 and SciPy 1.18.1 returned approximately `1.36e-9`. An error below `1e-6`
is a useful screening criterion consistent with the MATLAB warning threshold;
it is not an assertion implemented by the Python script or a guarantee for
all meshes and pressure fields.

`check_parts.py` first prints the maximum absolute finite-difference derivative
for each contribution (`theta`, `Rp`, `D`, `a5`); these first four values are
scales, not errors. It then prints a `relerr` value for each contribution.

**Current diagnostic limitation:** the same local run returned approximately
`1.88e-10`, `1.89e-10`, `1.46`, and `1.47e-10` for `theta`, `Rp`, `D`, and `a5`,
respectively. The `D` comparison therefore does not pass. This script constructs
its component matrices separately from `newton.py`; the discrepancy needs
investigation and must not be reported as a successful component check. The
complete-Jacobian check above passed for its own test field, which differs from
the field used in `check_parts.py`.

Both Python scripts report diagnostic values without enforcing a pass/fail
threshold. A zero exit status alone does not mean that the numerical checks
passed. Inspect the printed errors, and investigate non-finite values or large
relative errors before relying on the affected calculation.

## Settings used in the paper

Stopping criterion: relative increment below 1e-5 (at most 1000 iterations per step for the
fixed-point schemes, 200 for the Picard scheme in the comparison, 100 for Newton's method).
Linear solver: GMRES with an ILU preconditioner (drop tolerance 1e-4) recomputed every
three iterations. All runs are sequential (one CPU core); the cluster was used only to run
independent simulations at the same time.
