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

Both use a cell-centered FV grid. Set the thermal boundary conditions in `parameters.txt`.

```ini
scenario = ThermalConvectionFixed
discretization = FV
```

| FV scenario | Thermal boundary conditions |
| --- | --- |
| `ThermalConvectionFixed` (default) | Bottom `T = 1`, top `T = 0` |
| `ThermalConvectionFlux` | Bottom and top `dT/dy = -1` |

The explicit step depends on the grid spacing, diffusivity and velocity. A starting value for `hx = hy = 0.05` and `Pr = 10` is `tau = 0.00025`.
Use `continue = 0` for FV because recovery files contain FD node values.
