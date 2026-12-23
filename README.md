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

Choose one scenario in [`src/main.cpp`](src/main.cpp) and rebuild.
The default is `scenarios::ThermosolutalConvectionImplicit`.

| FV projection scenario | Explicit Euler | Implicit diffusion |
| --- | --- | --- |
| Flow and temperature | `ThermalConvectionExplicit` | `ThermalConvectionImplicit` |
| Flow, temperature and two concentrations | `ThermosolutalConvectionExplicit` | `ThermosolutalConvectionImplicit` |

The scenario selects the time scheme for all equations. Both versions use the same output format.
The explicit projection advances velocity without pressure, solves the Poisson equation directly
for pressure, then corrects the velocities in the cells and on the faces.

`scenarios::ThermalConvectionStream` advances vorticity and temperature with explicit Euler.
It solves the Poisson equation for the streamfunction each step.

Set the matching thermal boundary conditions in `parameters.txt`.

```ini
scenario = ThermalConvectionFixed
discretization = FV
```

| Thermal boundary conditions | Thermal convection | Ternary mixture with Soret effect |
| --- | --- | --- |
| Bottom `T = 1`, top `T = 0` | `ThermalConvectionFixed` (default) | `ThermosolutalConvectionFixed` |
| Bottom and top `dT/dy = -1` | `ThermalConvectionFlux` | `ThermosolutalConvectionFlux` |

The explicit step depends on the grid spacing, diffusivity and velocity. A starting value for `hx = hy = 0.05`, `Re = 1` and `Pr = 10` is `tau = 0.00025`.
Use `continue = 0` for FV because recovery files contain FD node values.

## Ternary mixture with the FV projection method

Both thermosolutal scenarios advance two independent concentrations for either thermal boundary condition.
Set the Schmidt numbers and Soret coefficients in `parameters.txt`. An example with opposite signs is

```ini
scenario = ThermosolutalConvectionFlux
Sc = 1000
Sc2 = 2000
psi = -0.2
psi2 = 0.1
```

Both Schmidt numbers default to 1000. The Soret coefficients default to `psi = -0.2` and `psi2 = 0.0`.

Both schemes compute buoyancy from `(Ra / Pr) * (T + C + C2)` at the start of the step.

* `ThermosolutalConvectionExplicit` advances both concentrations, then temperature, then velocity.
  This order uses the original temperature for the Soret term and the original face velocities for advection.
* `ThermosolutalConvectionImplicit` projects the velocity, advances temperature and then solves for both concentrations.
  The scalar equations use the corrected face velocities and the Soret term uses the updated temperature.

The wall condition is `dC/dn = psi * dT/dn` for each component with its own coefficient.
The field files include `C` and `C2` after `vy`. Both `w_temporal.dat` and `w_final.dat` report Sherwood numbers for each component.
`Sh_C` averages `ShDown_C` and `ShTop_C` from the ordinary diffusive gradients at the walls.
`Sh2_C` uses the volume average `1 + Sc * Ly * mean(vy * C) / delta_C`, where `delta_C` is the mean bottom minus top wall concentration.
The suffix `_C2` denotes the second component. The steady-state check tracks both estimates for each component.
A zero wall difference gives `NaN`. In that case a component with zero Soret coefficient is omitted from the check.
