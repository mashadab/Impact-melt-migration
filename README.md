# Impact melt migration

**Darcy–Stokes simulations of impact melt beneath Manannán crater on Europa and Selk crater on Titan.**

An impact can leave a pool of liquid water near the surface of an icy moon. As the surrounding ice deforms, the pool can sink and liquid can percolate through partially molten ice. This MATLAB model follows both processes alongside heat transport and refreezing. Its melt budget tracks how much liquid remains in the ice shell and how much crosses the shell base.

[Supplementary videos](#supplementary-videos) · [Model and inputs](#model-and-inputs) · [MATLAB options](#matlab-options) · [Results](#results) · [Example runs](#example-runs)

## Supplementary videos

The animations show saved simulations at permeability coefficients of **1.85 × 10⁻¹⁶ m²** and **1.85 × 10⁻⁸ m²**. The two panels in each video start from the same impact. The time above each panel is its own elapsed simulation time. Blue shading shows melt fraction, grayscale shows temperature, and streamlines are confined to dry shell ice. The histories track the volume of melt in the shell and the depth it has reached.

### SI_Video1 · Manannán crater, Europa

<!-- Drop SI_Video1.mp4 here and place the generated GitHub attachment URL on its own line below this comment. -->

[![Manannán simulations at low and high permeability](src/previews/europa.png)](https://github.com/mashadab/Impact-melt-migration/releases/download/paper-companion/SI_Video1.mp4)

[Download SI_Video1.mp4](https://github.com/mashadab/Impact-melt-migration/releases/download/paper-companion/SI_Video1.mp4)

### SI_Video2 · Selk crater, Titan

<!-- Drop SI_Video2.mp4 here and place the generated GitHub attachment URL on its own line below this comment. -->

[![Selk simulations at low and high permeability](src/previews/titan.png)](https://github.com/mashadab/Impact-melt-migration/releases/download/paper-companion/SI_Video2.mp4)

[Download SI_Video2.mp4](https://github.com/mashadab/Impact-melt-migration/releases/download/paper-companion/SI_Video2.mp4)

## Model and inputs

The solver advances a two-dimensional model of deforming ice and interstitial water. Each step solves for solid velocity and fluid pressure head on a staggered grid, computes the Darcy flux, and advances enthalpy through advection and conduction. Temperature and melt fraction are recovered from enthalpy. The impact cases use permeability $k = k_c \phi^3$, where $\phi$ is melt fraction. The porosity-wave benchmark uses $k = k_c \phi^2$.

[`impact_melt_migration.m`](impact_melt_migration.m) is the single entry point. The [`src/`](src/) directory contains the discrete operators, solver helpers, initial conditions, and README previews.

| Case key | Geometry and initial condition |
| --- | --- |
| `impact_melt_europa` | Axisymmetric Europa impact. The default Manannán case uses impact ID `03321` and a surface temperature of 100 K. |
| `impact_melt_titan` | Axisymmetric Selk impact initialized from the bundled `hc10` temperature and melt tables, with a surface temperature of 94 K. |
| `porosity_wave` | Cartesian benchmark with a localized porosity perturbation on a 256 × 1024 grid. |
| `centered_water` | A localized body of water in an insulated Cartesian box. |
| `controlled_sphere` | An axisymmetric melt pool initialized from a saved sphere with a specified melt volume, ice temperature, and shell thickness. |

## MATLAB options

Open the repository folder in MATLAB. The entry point adds `src/` to the MATLAB path and reads the bundled inputs relative to its own location. The examples use MATLAB name-value syntax, tested with **MATLAB R2022b**. A call returns its results in memory. Save the returned structure from MATLAB if you want to keep a run.

| Option | Default | Meaning |
| --- | --- | --- |
| `max_steps` | `10` | Maximum number of solver steps. Use `0` to load the initial state. |
| `final_years` | `Inf` | Upper limit on elapsed simulation time, in years. The run stops at this time or when it reaches the step limit. |
| `kc` | `1.85e-8` m² | Permeability coefficient. The porosity-wave default is `5.6e-11` m² and its coefficient must be positive. |
| `eta_0` | `1e14` Pa s | Reference ice viscosity. |
| `E_a` | `50e3` J/mol | Activation energy for temperature-dependent viscosity. |
| `fn` | `'03321'` | Europa impact ID. Pass a character vector so that leading zeros are preserved. |
| `basal_heat_flux` | `0` | Basal heat flux in model units. The two Cartesian cases use an insulated base. |
| `controlled_case_id` | `'base'` | Identifier for a controlled-sphere initial condition. |
| `initial_condition_file` | Empty | Path to a compatible controlled-sphere MAT file. The saved case ID must match `controlled_case_id`. |

The [bundled Europa impact IDs](src/data/europa) are `03313`, `03314`, `03321`, `03330`, `03400`, `03402`, `03701`, `03800`, and `04304`. The [bundled sphere IDs](src/data/controlled_sphere) are `base`, `volume_100`, `volume_50`, `volume_10`, `temperature_m10`, `temperature_0`, `shell_100`, and `shell_150`.

## Results

| Field | Contents |
| --- | --- |
| `completed_steps`, `time_years` | Number of completed steps and elapsed time at initialization and after each step. |
| `final_state.Grid.p` | Cell-centered grid. Multiply `xc` and `yc` by `length_scale_m` to convert coordinates to meters. |
| `final_state.temperature_K`, `final_state.phi`, `final_state.H` | Temperature in kelvin, liquid volume fraction, and nondimensional enthalpy at the end of the run. |
| `final_state.v_s_dimensionless`, `final_state.v_f_dimensionless`, `final_state.q_r_dimensionless` | Solid velocity, fluid velocity, and Darcy volume flux from the last flow solve. The velocity scale in m/s is `thermal_diffusivity_m2_s / length_scale_m`. |
| `final_state.p_head_dimensionless`, `flow_time_years` | Nondimensional pressure head and the time of the last flow solve. Flow fields are evaluated at the beginning of that transport step. |
| `melt_budget.history` | Time series for the axisymmetric cases with melt volume, cumulative net delivery, net refreezing, and melt penetration depth. |

The budget uses the face at elevation zero as the shell base. Positive delivery is net downward liquid transport across that face. The melt front is the lowest shell cell with a melt fraction of at least $10^{-3}$. An initialization-only call returns the starting thermal and melt fields and leaves the flow arrays empty.

**Authors** · Mohammad Afzal Shadab, Steven D. Vance, Elizabeth A. Silber, Alvaro P. Crosta, Evan Carnahan, Jacob S. Jordan, and Marc Andre Hesse

**License** · [MIT](LICENSE)

## Example runs

Run the examples from the repository folder in MATLAB. The short step limits make it easy to inspect each setup. The supplementary videos show the full archived simulations.

### Europa · Manannán and an alternate impact geometry

Run Manannán at the two permeability coefficients shown in SI_Video1. The third call selects a different bundled Europa impact.

```matlab
europa_low = impact_melt_migration('impact_melt_europa', ...
    kc=1.85e-16, max_steps=3);
europa_high = impact_melt_migration('impact_melt_europa', ...
    kc=1.85e-8, max_steps=3);
europa_other = impact_melt_migration('impact_melt_europa', ...
    fn='03314', max_steps=3);
```

### Titan · Selk

Run Selk at the two permeability coefficients shown in SI_Video2.

```matlab
titan_low = impact_melt_migration('impact_melt_titan', ...
    kc=1.85e-16, max_steps=3);
titan_high = impact_melt_migration('impact_melt_titan', ...
    kc=1.85e-8, max_steps=3);
```

### Porosity-wave benchmark

Inspect the initial porosity wave, then advance the full grid by one step. The full-grid solve is larger than the Europa and Titan examples.

```matlab
wave_initial = impact_melt_migration('porosity_wave', max_steps=0);
wave_step = impact_melt_migration('porosity_wave', max_steps=1);
```

### Centered water body

```matlab
centered = impact_melt_migration('centered_water', max_steps=3);
```

### Controlled spherical melt pool

Run the baseline sphere and the bundled 100 km³ melt-pool variant.

```matlab
sphere = impact_melt_migration('controlled_sphere', ...
    controlled_case_id='base', max_steps=3);
sphere_100 = impact_melt_migration('controlled_sphere', ...
    controlled_case_id='volume_100', max_steps=3);
```

### Stop at a specified time and inspect the output

This example runs Europa for up to 0.01 years or 20 steps, whichever comes first. The cell-centered fields are reshaped to rows of elevation and columns of radius.

```matlab
run = impact_melt_migration('impact_melt_europa', ...
    final_years=0.01, max_steps=20);

grid = run.final_state.Grid.p;
radius_km = grid.xc * run.length_scale_m / 1e3;
elevation_km = grid.yc * run.length_scale_m / 1e3;
melt_fraction = reshape(run.final_state.phi, grid.Ny, grid.Nx);
temperature_K = reshape(run.final_state.temperature_K, grid.Ny, grid.Nx);
melt_budget = run.melt_budget.history;

imagesc(radius_km, elevation_km, melt_fraction);
axis xy equal tight;
xlabel('Radius (km)');
ylabel('Elevation above shell base (km)');
colorbar;
title('Melt fraction');
```