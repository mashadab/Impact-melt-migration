# Titan impact melt in the shared solver

```matlab
addpath('model_and_dependencies')
o = struct('max_steps',3,'save_state_snapshots',true, ...
    'output_dir',fullfile(pwd,'Output','my_titan_run'));
r = run_darcy_stokes_case('impact_melt_titan',o);
% Or: r = Titan_wrapper_noflow(3,o);
% Use o.initial_only=true to return/save t=0 without solving or advancing.
```

The Titan key adds setup branches to `darcy_stokes_2D_cases.m`. It uses the
same corrected S3 flow solve, pressure-head correction, Darcy flux, viscosity
functions, enthalpy transport, phase recovery and timestep controls as Europa.
The original wave and Europa entry points are retained. The legacy
`Titan_wrapper.m` still calls its old solver; use the new key or wrapper above.

Initial fields come only from the versioned repository-root files
`Shigeru_data/hc10_melt_t0.dat` and `Shigeru_data/hc10_temp_t0.dat`.
Paths are resolved relative to the solver, independent of the working directory.
No Wakita MAT file or Europa initial-condition file is loaded for Titan.
The interpolation follows `impactorTempMeltFuncDSModPresForm2Stokes_Titan.m`,
using linear `griddata` at 50 radial by 150 vertical samples over 0–20 km and
0–60 km, melt percentages divided by 100, negative melt clipped to zero,
and missing values replaced by zero melt and 94 K. The original interpolation
samples include the endpoints; their arrays initialize the shell cells as in
the legacy setup. Temperature and melt are subsequently recovered from
enthalpy by the existing shared phase model.

The imported temperature and melt fields are not in phase equilibrium under
this model. At t=0 the requested raw shell melt inventory is 232.337733 km³;
recovering phases from its enthalpy, before any transport, gives 192.969427 km³
(16.9444% less). The code preserves the raw t=0 fields and the existing solver
phase recovery. The initial adjustment is consequently included in the net
phase-change budget; it should not be interpreted as migration or time-resolved
cooling. `verify_Titan_S3` reports both inventories.

The cylindrical flow domain is r=0–20 km, z=-12–60 km on 50 by 180 cells.
The 30 added lower rows start with zero melt at 273 K, matching current
Europa initialization. There is no Europa-specific lower-shell melt mask
applied to the Shigeru fields. The length scale remains d=20 km; the shell
height is 3*d. The old Titan interpolation width was 20 km but its flow
grid used xmax=1.5, or 30 km. This setup uses xmax=20 km/d to avoid stretching
the input radially.

The shared Titan case prescribes **94 K** at the top. Europa remains at 100 K.
Titan uses T_t = 94 K and DT = 273 - 94 = 179 K throughout the existing
nondimensionalization, enthalpy and viscosity conversions. The separate boundary
override is removed. Europa retains T_t = 100 K and DT = 173 K. Missing initial
Titan temperatures also use 94 K. All material walls
are impermeable with free-slip solid flow. Enthalpy has a fixed cold top
and insulated sides/base; basal enthalpy and melt evolve freely. The same
optional `basal_heat_flux` as Europa is supported, defaulting to zero.
As for Europa, `initial_only` preserves the input top row; the fixed top
enthalpy is applied during each transport step.

Titan gravity is 1.352 m/s² and ice density is 920 kg/m³. Default parameters
match the current Titan wrapper: eta_0=1e14 Pa s, E_a=50e3 J/mol and
kc=1.85e-8 m², with k=kc*phi^3. Override these through `o.eta_0`, `o.E_a`
and `o.kc`. The Titan dataset is fixed to hc10; `o.fn` does not select a
different dataset.

Melt budgets, depletion stopping and optional state snapshots use the same
geometry-aware diagnostic/export helpers as Europa, including net downward
delivery across z=0. Their existing helper names contain `Europa`; the
calculations use the supplied Titan grid and scales. Outputs default to
`Output/impact_melt_titan`, separate from the other cases.

## Eight-case research queue

From the repository root on Windows, run

    ./scripts/launch_Titan_S3_sweep.ps1 -ScheduledTask

The coefficients are 1.85e-16, 1.85e-14, 1.85e-12, 1.85e-11, 1.85e-10,
1.85e-9, 1.85e-8 and 1.85e-7 m². The queue runs them sequentially in its
recorded order. Override the order or subset with -KcValues. Use -PrepareOnly
to freeze the sources and inputs without starting calculations.

run_Titan_until_depleted uses the same research options as Europa, including
snapshot and checkpoint triggers, corrected pressure head and conductivity
time stepping, a 0.5% initial-shell-liquid stopping threshold, no final-year
cutoff and a ten-million-step limit. The launcher checks the option blocks
against each other before preparation.

The queue freezes all MATLAB sources and both hc10 text files. Each case
checks the hashes before it starts. Source revision, startup checks,
configuration, full saved states and melt budgets accompany the results.
The latest sweep path is recorded in tmp/Titan_S3_latest_sweep.txt.
queue.json records the current case and MATLAB process. Existing checkpoints
are retained for diagnosis and do not provide automatic restart.

## Stop on NaN or Inf

The original corner averaging and linear solver are retained. With Titan
T_t = 94 K, cells at or above 94 K have nonnegative dimensionless temperature.
The rerun retains nonfinite detection to verify the entire trajectory.

check_titan_finite rejects nonfinite effective viscosities, reduced flow
matrices and forcing, solutions, velocities, Darcy flux, pressure head,
time steps, enthalpy and phase fields. The matrix check uses the same
boundary projection as the solver, excluding discarded boundary rows.
Valid values pass unchanged. The existing handling of unused outer
corner placeholders is preserved.

A detected failure writes NAN_STOP.json and NAN_STOP_fields.mat, then throws
Titan:NonfiniteDetected. The case terminates and the queue starts no later
case. The independent worker writes USER_ALERT.txt and displays a Windows
error dialog with the coefficient, step, time and stage.

preflight_Titan_surface_boundary runs two updates for every queued
coefficient and checks the actual top-row temperature against 94 K. It also
verifies the receiving layer initialization, input inventory, finite fields,
and deliberate NaN and Inf rejection. The scheduled task runs these checks
before the production queue. verify_Titan_S3 exercises the initial mapping,
three updates, basal heat input and the depletion controls.

## Independent execution

-ScheduledTask registers an on-demand Windows Task Scheduler job under the
current logged-in user. Registering a task requires Windows permissions.
The job continues when Codex closes. Its wakefulness request prevents
automatic system sleep while allowing the screen to turn off.

Actual sleep and hibernation suspend computation. Closing the lid may invoke
sleep according to the laptop settings. Keep the computer powered and the
Windows user logged in. Locking the screen is compatible with the task.

The scheduled task name is saved in scheduled_task_name.txt. The worker
records its process and wakefulness request in independent_worker.json and
releases the request when the queue finishes or fails. It stops with a
Windows alert on an unexpected queue error as well as a nonfinite result.
