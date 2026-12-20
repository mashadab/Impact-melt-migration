# Impact melt migration

**A MATLAB model of how water from impact craters moves through the ice shells of Europa and Titan.**

An impact can leave a pool of liquid water near the surface of an icy moon. The surrounding ice deforms as the pool sinks, and liquid can also percolate through partially molten ice. This coupled Darcy–Stokes model follows both processes alongside heat transport and refreezing.

[Supplementary videos](#supplementary-videos) · [Run the model](#run-the-model) · [Choose a case](#choose-a-case)

## Supplementary videos

<table>
  <tr>
    <th>Europa · Manannán crater</th>
    <th>Titan · Selk crater</th>
  </tr>
  <tr>
    <td align="center">
      <a href="https://github.com/mashadab/Impact-melt-migration/releases/download/paper-companion/SI_Video1.mp4"><img src="src/previews/europa.png" alt="Manannán crater simulation comparing the shape and depth of melt at low and high permeability" width="400"></a>
    </td>
    <td align="center">
      <a href="https://github.com/mashadab/Impact-melt-migration/releases/download/paper-companion/SI_Video2.mp4"><img src="src/previews/titan.png" alt="Selk crater simulation comparing ice temperature and melt penetration at low and high permeability" width="300"></a>
    </td>
  </tr>
  <tr>
    <td align="center"><a href="https://github.com/mashadab/Impact-melt-migration/releases/download/paper-companion/SI_Video1.mp4"><strong>SI_Video1</strong> · MP4</a></td>
    <td align="center"><a href="https://github.com/mashadab/Impact-melt-migration/releases/download/paper-companion/SI_Video2.mp4"><strong>SI_Video2</strong> · MP4</a></td>
  </tr>
</table>

Each video compares two permeability coefficients using the same initial impact in both panels. The labels above the cross-sections show elapsed model time for each panel. Blue shading shows melt fraction, grayscale shows ice temperature, and streamlines are drawn in dry ice. The histories below track melt volume and penetration depth.

## Run the model

Open the repository folder in MATLAB. The example runs three time steps for Europa and returns the grid, temperature and melt fraction in memory.

```matlab
result = impact_melt_migration('impact_melt_europa', max_steps=3);
grid = result.final_state.Grid.p;
melt_fraction = reshape(result.final_state.phi, grid.Ny, grid.Nx);
temperature_K = reshape(result.final_state.temperature_K, grid.Ny, grid.Nx);
```

Set `max_steps=0` to inspect the initial condition or use `final_years` to cap the simulated time. To change the permeability coefficient, pass `kc` in m².

```matlab
selk = impact_melt_migration('impact_melt_titan', max_steps=3, kc=1.85e-16);
```

## Choose a case

| Case key | Setup |
| --- | --- |
| `impact_melt_europa` | Axisymmetric Manannán impact. Use `fn` to select a different bundled Europa impact ID. |
| `impact_melt_titan` | Axisymmetric Selk impact with a 94 K surface. |
| `porosity_wave` | Cartesian porosity-wave benchmark. |
| `centered_water` | A localized body of water in an insulated Cartesian box. |
| `controlled_sphere` | Axisymmetric spherical melt pool. Use `controlled_case_id` to select a bundled initial condition. |

[`impact_melt_migration.m`](impact_melt_migration.m) is the model entry point. [`src/`](src/) contains the discrete operator toolbox routines and the input fields used to initialize the cases.

**Authors** · Mohammad Afzal Shadab, Steven D. Vance, Elizabeth A. Silber, Alvaro P. Crosta, Evan Carnahan, Jacob S. Jordan, and Marc Andre Hesse

**License** · [MIT](LICENSE)
