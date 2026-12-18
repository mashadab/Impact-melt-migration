# Rapid migration of impact melt through ocean world ices: Selk crater on Titan and Mannann’an crater on Europa

## Overview

This project investigates how impact-generated melt moves through the ice shells of ocean worlds like **Titan** and **Europa**. Traditional models only considered slow downward sinking (viscous foundering), but here we introduce **ice compaction and melt percolation through pores and fractures** alongside viscous foundering and heat transport.

Our results show that infiltration can speed up melt migration by **three orders of magnitude**, greatly enhancing the chance that surface materials reach subsurface oceans. We also propose a new dimensionless parameter — the **infiltration–foundering time ratio** — to predict whether infiltration or foundering dominates.

These findings provide more realistic estimates of post-impact material transport and habitability, with direct implications for upcoming missions such as **Europa Clipper** and **Dragonfly**.


---

## Authors
- Mohammad Afzal Shadab<sup>1,2,3</sup> (mashadab@princeton.edu) ⭐
- Steven D. Vance<sup>4</sup> (steven.d.vance@jpl.nasa.gov)
- Elizabeth A. Silber<sup>5</sup>
- Alvaro P. Crosta<sup>6</sup>
- Evan Carnahan<sup>7</sup>
- Jacob S. Jordan<sup>8</sup>
- Marc Andre Hesse<sup>9,10</sup> (mhesse@jsg.utexas.edu)

⭐ = corresponding author  

## Affiliations
1. Oden Institute for Computational Engineering and Sciences, The University of Texas at Austin, Austin, TX 78712, USA  
2. Centre for Planetary Systems Habitability, The University of Texas at Austin, Austin, TX 78712, USA  
3. Department of Civil and Environmental Engineering, Princeton University, Princeton, NJ 08544, USA  
4. Jet Propulsion Laboratory, California Institute of Technology, Pasadena, CA 91109, USA  
5. Department of Earth Sciences, Western University, London, ON N6A 5B7, Canada  
6. Institute of Geosciences, University of Campinas (UNICAMP), Campinas, SP 13083-970, Brazil  
7. Zendar, Berkeley, CA 94710, USA  
8. Mati Carbon, Houston, TX 77019, USA  
9. University of Texas Institute for Geophysics, Austin, TX 78758, USA  
10. Department of Geological Sciences, Jackson School of Geosciences, The University of Texas at Austin, Austin, TX 78712, USA  


## Citation
If you use this code or data, please cite:  
[1] Shadab, M.A., Vance, S.D., Silber, E.A., Crosta, A.P., Carnahan, E., Jordan, J.S. and Hesse, M.A., 2025. Rapid migration of impact melt through ocean world ices: Selk crater on Titan and Mannann’an crater on Europa (under review).

## Getting Started

### S3-based shared solver

The current shared solver is `model_and_dependencies/darcy_stokes_2D_cases.m`,
copied from the working `porosity_wave_2D_Jake_minimal.m` baseline with case
selection through if/else branches. Run a short case from the repository root:

```matlab
addpath('model_and_dependencies')
o = struct('max_steps',10,'output_dir',fullfile(pwd,'Output','my_europa_run'));
r = run_darcy_stokes_case('impact_melt_europa',o);
% Use 'porosity_wave' for the Cartesian validation case.
% Use 'impact_melt_titan' for Titan with Shigeru hc10 text initial data.
```

Europa uses cylindrical coordinates, an impermeable base, and permeability
`k = kc * phi^3`; the wave case retains its `phi^2` law. The Europa lower region
at z < 0 starts with zero melt and a temperature of 273 K. For the research run
with `kc = 1.85e-8 m^2`, `run_Europa_until_depleted` runs until shell melt above
z = 0 falls to 0.5% of its initial volume, subject to a safety step limit.

See [the case setup](model_and_dependencies/S3_CASE_SWITCH_README.md),
[Titan setup](model_and_dependencies/TITAN_S3_SETUP.md),
[melt budget definitions](model_and_dependencies/EUROPA_MELT_BUDGET.md), and
[research output schedule](model_and_dependencies/EUROPA_RESEARCH_OUTPUTS.md).
For a separate research run from a frozen, commit-labelled source tree, use
`./scripts/launch_Europa_S3_research.ps1` on Windows. The
[launch guide](docs/EUROPA_S3_RESEARCH_LAUNCH.md) records the exact configuration.
The default remains the corrected shared `impact_melt_europa` switch with
`kc = 1.85e-8 m^2`.
The [independent 100-step comparison](docs/EUROPA_REPRODUCIBILITY.md) records
exact agreement with the long run over that interval. Generated results,
videos, temporary files, and autosaves remain local. Required wave CSV inputs
and existing Europa initial-condition MAT files are versioned; large local
wave-history MAT files are excluded.

### Legacy wrappers
After cloning the repository and installing the required libraries, run the Matlab file for Titan and Europa called `Titan_wrapper.m` and `Europa_wrapper.m`. The scripts to make the videos separately are `Titan_video_creation.` and `Europa_video_creation.m` for Titan and Europa respectively. Comments are provided in the code. Output figures are located in the `\Figures` folder. Output matlab data is in `\Output` folder. 

## Melt migration with and without different motion of melt and ice phases
The following videos show the melt fraction (0 = all ice, 1 = all melt) and temperatures for the simulation outputs ran in cylindrical r-z coordinates (axisymmetric) at different time instants mentioned on the right. The inputs conditions come from iSALE outputs for Mannanan crater on Europa from Cox and Bauer (2015) and Selk crater from Wakita et. al (2023).

## Titan
### Without differential motion
https://github.com/user-attachments/assets/165d2d0c-c7b5-4f5f-854f-49be701ec758


### With differential motion
https://github.com/user-attachments/assets/9a5e8edf-5919-4a18-a072-86fe3f0685c1


## Europa
### Without differential motion
https://github.com/user-attachments/assets/8775b99a-a6f4-4c33-811d-b0dbe380db2c

### With differential motion
https://github.com/user-attachments/assets/31448149-b997-4603-ad6c-abe6d6615743

