<div align="center">

# AeroCore

**Real-time 6-DoF aerodynamic engine in pure C++17.**<br>
3D Vortex-Ring VLM · 3D Vortex Splats · 2.7 KB AI Viscous Surrogate · Koopman Lookahead

[![Build & Benchmark](https://github.com/Losos2838/AeroCore/actions/workflows/ci.yml/badge.svg)](https://github.com/Losos2838/AeroCore/actions/workflows/ci.yml)
[![C++17](https://img.shields.io/badge/C%2B%2B-17-00599C?logo=cplusplus&logoColor=white)](https://isocpp.org/)
[![Zero Dependencies](https://img.shields.io/badge/dependencies-zero-success)](#quick-start)
[![Tick Rate](https://img.shields.io/badge/1%20CPU%20thread-2%2C980%20Hz%20(0.34%20ms)-brightgreen)](#benchmarks)
[![License: MIT](https://img.shields.io/badge/license-MIT-blue.svg)](LICENSE)

<br>

<img src="docs/images/aero_windtunnel.gif" alt="AeroCore 2D Wind Tunnel & Vortex Wake" width="49%" />
<img src="docs/images/wing3d_stall.gif" alt="AeroCore 3D Vortex-Ring Wing Stall" width="49%" />

<br>

*Validated against **Cessna 172R Skyhawk** POH / FAA TCDS 3A12 &nbsp;·&nbsp; **Cessna 172S** preset included &nbsp;·&nbsp; Runs on Windows, Linux & macOS*

</div>

---

## Why AeroCore?

Most game flight models rely on static lookup tables (`CL(α)`, `CD(α)`), which break down in deep stall, rapid gusts, ground effect, asymmetric spins, and mountain rotor turbulence. Full CFD solves those phenomena accurately—but takes minutes per frame.

**AeroCore** bridges that gap in **0.34 ms per physics step on a single CPU thread**:

| Feature | Classic Lookup Tables | Full CFD | **AeroCore (C++17)** |
|---|---|---|---|
| **3D Lift & Downwash** | Static 1D curves | Full Navier–Stokes | **48-ring 3D VLM + unsteady `ρ·dΓ/dt·dS`** |
| **Wake & Tip Vortices** | None | Volumetric mesh | **~108 live 3D Winckelmans–Leonard splats** |
| **Viscous Separation** | Hand-tuned stall clamp | Turbulence model | **Embedded 2.7 KB AI surrogate (64-panel Hess–Smith + Thwaites–Head)** |
| **Ground Effect** | Scalar `f(h/b)` multiplier | Moving ground plane | **Mirror-image 3D vortex splats underground** |
| **Stall Prediction** | Reactive (`AoA > AoA_crit`) | N/A | **Linear Koopman operator (`1.2 s` lookahead in `25 µs`)** |
| **Cost per Step** | `~5 µs` | Minutes – hours | **`335.6 µs` (`2,980 Hz` on 1 CPU core)** |

---

## Physics Under the Hood

<table>
<tr>
<td width="50%" valign="top">

### Aerodynamics & Wake
- **48-ring 3D Vortex-Ring VLM** coupled with a **2.7 KB embedded neural viscous surrogate** (`-20° .. +90°` AoA) trained on closed 64-panel NACA 2412 Hess–Smith + Thwaites–Head boundary layer solves.
- **Unsteady added-mass lift** (`ρ · dΓ/dt · dS`) per wing strip with dynamic separation lag.
- **3D Vortex Splats** (48-byte GPU/particle-ready structs) with symmetric pairwise convection and moment-conserving far-field coalescence.
- **True mirror-image ground effect** below `AGL < WingSpan`.

</td>
<td width="50%" valign="top">

### Propulsion, Airframe & Atmosphere
- **3D Azimuthal Blade-Element Propeller** (`AeroPropeller.h`): Cessna 172R `IO-360-L2A` (**160 BHP @ 2400 RPM**) + `McCauley 1C235/LFA7570` (**75" × 70"**) — reproduces **P-factor**, **gyroscopic precession**, **helical slipstream swirl**, **reaction torque**, and **idle-dive windmilling drag**.
- **7-Station 3D Fuselage** (`AeroFuselage.h`): Munk slender-body moments, nonlinear crossflow drag, flat-spin yaw damping, H/V-tail wake blanking, and multi-harmonic stall buffet.
- **Aeroelasticity, Density Altitude & Icing**: 1st-mode wingtip bending/washout twist, trim & yoke hinge forces (`N`), `IAS` vs `TAS`, barometric/ISA thrust lapse, and leading-edge `IceAccretion (0..1)`.
- **Living 3D Atmosphere** (`AeroAtmosphere.h`): ridge lift & leeward rotors, asymmetric thermals, wind shear, and 3D divergence-free turbulence.

</td>
</tr>
</table>

---

## Validation: Cessna 172R POH & Roskam / DATCOM

<p align="center">
  <img src="docs/images/c172_benchmark_validation.png" alt="Cessna 172 Validation Curves" width="49%" />
  <img src="docs/images/c172_real_spin_3d.png" alt="3D Spin Trajectory" width="49%" />
</p>

| Metric | AeroCore (C172R) | Reference (POH / Roskam) |
|---|---|---|
| **MTOW / Powerplant** | `1,111.3 kg` / `160 BHP @ 2400 RPM` | `2,450 lb (1,111 kg)` / `IO-360-L2A` |
| **Static Full-Throttle RPM** | **`2,071 RPM`** | `2,065 – 2,165 RPM` (POH) |
| **Cruise RPM (105 kt, 75%)** | **`2,267 RPM`** (`η = 0.78`) | `2,200 – 2,350 RPM` (POH) |
| **Lift Slope $C_{L\alpha}$** | **`+5.62 /rad`** | `+4.5 .. +5.5 /rad` |
| **Pitch Stability $C_{m\alpha}$** | **`-0.72 /rad`** | `-0.4 .. -0.7 /rad` |
| **Elevator Authority $C_{m\delta e}$** | **`-0.92 /rad`** | `-0.9 .. -1.3 /rad` |
| **Directional Stability $C_{n\beta}$** | **`+0.065 /rad`** | `+0.06 .. +0.10 /rad` |
| **Clean Fuse + Gear $C_{D0}$** | **`0.0213`** | `~0.022 – 0.026` |

---

## Benchmarks

*Single CPU thread, MSVC `/O2`, zero heap allocations in the stepping loop:*

| Workload | Time / Step | Max Tick Rate |
|---|---|---|
| 6-DoF VLM + AI + Prop + Fuse *(no splats)* | `214.0 µs` | **4,672 Hz** |
| Full 6-DoF + Live 3D Vortex Splats *(~108 splats)* | `316.1 µs` | **3,163 Hz** |
| Full 6-DoF + 3D Splats + Living 3D Atmosphere | `335.6 µs` | **2,980 Hz** |
| 300-Step Koopman Lookahead *(1.2 s ahead)* | `24.7 µs` total | **0.08 µs / step** |

---

## Quick Start

Zero external libraries required—just CMake and a C++17 compiler:

```bash
git clone https://github.com/Losos2838/AeroCore.git
cd AeroCore/cpp
cmake -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --config Release
./build/Release/aero_benchmark   # Windows
# ./build/aero_benchmark         # Linux / macOS
```

### Repository Structure

```text
AeroCore/
├── .github/workflows/ci.yml   # Cross-platform build & benchmark CI (Win / Linux / macOS)
├── cpp/
│   ├── CMakeLists.txt
│   ├── include/AeroCore/      # Modular zero-dependency headers + FAeroSolver
│   └── src/                   # AeroSolver.cpp, main_benchmark.cpp
└── docs/images/               # Animated GIFs & validation plots
```

---

## Roadmap

- [x] 3D Vortex-Ring VLM + 2.7 KB AI Viscous Surrogate (`NACA 2412`)
- [x] 3D Vortex Splats with mirror-image ground effect
- [x] 3D Blade-Element Propeller (`Cessna 172R` validated) & 7-station Fuselage
- [x] Unsteady added mass, wing aeroelasticity, Density Altitude & icing
- [x] Living 3D Atmosphere & Koopman 1.2 s lookahead predictor
- [x] Cross-platform GitHub Actions CI
- [ ] 3-point spring-damper landing gear, tire friction & crosswind rollout
- [ ] Multi-airfoil AI surrogates (`NACA 0012`, laminar/glider profiles) + JSON aircraft configs
- [ ] Deeper asymmetric spin tuning

## Unreal Engine 5 Plugin (*AeroCore Pro*)

A dedicated **Unreal Engine 5.x Plugin** (`UAeroFlightComponent`, `AAeroAtmosphereActor`, Blueprint telemetry/controls, and Niagara 3D vortex trail export) is in development for **FAB**.

---

<details>
<summary><b>Описание на русском (RU)</b></summary>
<br>

**AeroCore** — открытое C++17 ядро аэродинамики реального времени без внешних зависимостей (откалибровано по POH **Cessna 172R**, с пресетом **Cessna 172S**). Вместо табличных кривых считает 3D вихревую решётку VLM, 3D вихревые сплаты с зеркальным экранным эффектом, встроенную нейросеть пограничного слоя (2.7 КБ), 3D лопастной винт (P-фактор, гироскопическая прецессия, закрутка потока, авторотация), 7-секционный фюзеляж с затенением хвоста, аэроупругость, обледенение, плотность атмосферы (Density Altitude) и оператор Купмана для предсказания срыва на 1.2 секунды вперёд. Скорость — **0.34 мс/шаг (2 980 Гц)** на одном потоке CPU. Готовый плагин для **Unreal Engine 5** разрабатывается отдельно для **FAB**.

</details>

---

## License

Released under the [MIT License](LICENSE). If AeroCore is useful or inspiring for your sim or game, consider leaving a ⭐ on GitHub!
