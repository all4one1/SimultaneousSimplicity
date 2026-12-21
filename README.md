# SimultaneousSimplicity

Build with Visual Studio 2022 or newer, C++ build tools, and the Windows 10/11 SDK.
Select one of the following solution configurations with platform `x64`:

| Configuration | CUDA Toolkit required |
| --- | --- |
| `Debug-CPU`, `Release-CPU` | No |
| `Debug-CUDA`, `Release-CUDA` | CUDA 12.8 with Visual Studio integration |

The default configuration is `Debug-CPU`. CPU configurations do not import CUDA build
customizations, compile `.cu` sources, or link CUDA libraries. Each configuration uses
its own output directory under `x64/`.
CPU configurations use the default MSVC toolset of the installed Visual Studio;
CUDA configurations retain the MSVC v143 toolset and CUDA 12.8 settings.

From a Visual Studio Developer Command Prompt:

```bat
msbuild SimultaneousSimplicity.sln /p:Configuration=Release-CPU /p:Platform=x64
```

The configuration names `Debug` and `Release` have been replaced by `Debug-CUDA` and
`Release-CUDA`.

## Selecting a scenario

Choose the scenario type on the line that constructs `scenario` in `src/main.cpp` and rebuild.

* `scenarios::ThermalConvectionStream` advances vorticity and temperature with explicit Euler. It solves the Poisson equation for the streamfunction each step.
* `scenarios::ThermalConvection` uses the projection method and implicit heat diffusion.
* `scenarios::ThermosolutalConvection` uses the projection method with temperature and two concentrations. Include `scenarios/thermosolutal_convection.h` for this type.

Set the matching thermal boundary conditions in `parameters.txt`.

```ini
scenario = ThermalConvectionFixed
discretization = FV
```

| Thermal boundary conditions | Thermal convection | Ternary mixture with Soret effect |
| --- | --- | --- |
| Bottom `T = 1`, top `T = 0` | `ThermalConvectionFixed` (default) | `ThermosolutalConvectionFixed` |
| Bottom and top `dT/dy = -1` | `ThermalConvectionFlux` | `ThermosolutalConvectionFlux` |

The two thermal scenarios solve only for flow and temperature, regardless of the Soret coefficients.

The explicit step depends on the grid spacing, diffusivity and velocity. A starting value for `hx = hy = 0.05` and `Pr = 10` is `tau = 0.00025`.
Use `continue = 0` for FV because recovery files contain FD node values.

## Ternary mixture with the FV projection method

`ThermosolutalConvection` advances two independent concentrations for both thermal boundary conditions.
Set the Schmidt numbers and Soret coefficients in `parameters.txt`. An example with opposite signs is

```ini
scenario = ThermosolutalConvectionFlux
Sc = 1000
Sc2 = 2000
psi = -0.2
psi2 = 0.1
```

Both Schmidt numbers default to 1000. The Soret coefficients default to `psi = -0.2` and `psi2 = 0.0`.

1. Compute buoyancy from `(Ra / Pr) * (T + C + C2)` at the start of the step and project the velocity.
2. Advance temperature using the corrected face velocities.
3. Solve directly for `C` and `C2` with the same face velocities. Each solve uses the old concentration for advection, the new concentration for diffusion and the new temperature for the Soret term.

The wall condition is `dC/dn = psi * dT/dn` for each component with its own coefficient.
The field files include `C` and `C2` after `vy`. Both `w_temporal.dat` and `w_final.dat` report Sherwood numbers for each component.
`Sh_C` averages `ShDown_C` and `ShTop_C` from the ordinary diffusive gradients at the walls.
`Sh2_C` uses the volume average `1 + Sc * Ly * mean(vy * C) / delta_C`, where `delta_C` is the mean bottom minus top wall concentration.
The suffix `_C2` denotes the second component. The steady-state check tracks both estimates for each component.
A zero wall difference gives `NaN`. In that case a component with zero Soret coefficient is omitted from the check.
