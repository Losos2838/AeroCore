# AeroCore — Real-Time 6-DoF Vortex-Splat & AI-Viscous Aerodynamic Engine (C++17)

[![C++17](https://img.shields.io/badge/C%2B%2B-17-blue.svg)](https://isocpp.org/)
[![License: MIT](https://img.shields.io/badge/License-MIT-green.svg)](LICENSE)
[![Speed](https://img.shields.io/badge/Single--Thread-2%2C980%20Hz%20(0.34%20ms)-brightgreen.svg)](#benchmarks)

**AeroCore** is a zero-dependency C++17 real-time 6-DoF aerodynamic engine for light aircraft (default configuration validated against the **Cessna 172R Skyhawk** POH / FAA TCDS 3A12, with **Cessna 172S** preset included).

Instead of lookup tables or simplified arcade lift curves, AeroCore solves **live 3D Vortex-Ring VLM + 3D Vortex Splats + an embedded 2.7 KB AI Viscous Boundary-Layer Surrogate + a Lyapunov-stable Koopman Lookahead Operator** in **0.34 ms per step (~2,980 Hz on a single CPU thread)**.

<p align="center">
  <img src="docs/images/aero_windtunnel_showcase.png" alt="AeroCore 2D Wind Tunnel Showcase" width="49%" />
  <img src="docs/images/wing3d_hero.png" alt="AeroCore 3D Vortex-Ring Wing & Splats" width="49%" />
</p>

---

## Key Physics Features

- **3D Vortex-Ring VLM (48 rings) + Embedded AI Viscous Surrogate (`2.7 KB`):**
  - Pre-trained on a closed 64-panel NACA 2412 Hess–Smith potential solver coupled with a Thwaites–Head integral boundary layer and post-stall aerodynamics (`-20° .. +90°` AoA).
  - Unsteady added-mass lift (`ρ · dΓ/dt · dS`) per wing strip and dynamic stall separation lag.
- **3D Vortex Splats & True Mirror Ground Effect:**
  - Winckelmans–Leonard algebraic vorticity kernel with symmetric pairwise convection and moment-conserving far-field coalescence (~100 active splats, GPU/particle-ready 48-byte structs).
  - True underground mirror-image 3D vortex splats when `AGL < WingSpan` for physical ground-effect cushion.
- **3D Azimuthal Blade-Element Propeller (`AeroPropeller.h`):**
  - Default **Cessna 172R**: Lycoming IO-360-L2A (**160 BHP @ 2400 RPM**) + McCauley 1C235/LFA7570 (**75" × 70"**).
  - Naturally reproduces **P-Factor**, **gyroscopic precession**, **reaction roll torque**, **helical slipstream swirl** over the tail, and **idle-dive windmilling airbrake**.
- **7-Station 3D Fuselage & Dynamic Tail Blanking (`AeroFuselage.h`):**
  - Munk slender-body moments, nonlinear crossflow drag, flat-spin yaw damping, dynamic H-tail/V-tail wake blanking, and multi-harmonic stall buffeting.
- **Aeroelasticity, Density Altitude & Wing Icing:**
  - 1st-mode wingtip bending & washout twist under G-load, aerodynamic elevator trim & yoke hinge forces (`N`).
  - Full barometric/ISA density altitude (`IAS` vs `TAS`, engine thrust lapse) and leading-edge `IceAccretion (0..1)`.
- **Living 3D Atmosphere (`AeroAtmosphere.h`):**
  - Mountain ridge lift & leeward rotors, asymmetric thermal columns, vertical wind shear, and 3D divergence-free spatial turbulence.
- **Linear Koopman Lookahead Operator (`AeroKoopman.h`):**
  - Lyapunov-stable (`ρ(K) = 0.9735 < 1`), 124 floats — predicts **300 steps (1.2 s) ahead in 25 µs** for proactive stall warning or AI pilots.

---

## Validation Against Cessna 172R POH & Roskam / DATCOM

<p align="center">
  <img src="docs/images/c172_benchmark_validation.png" alt="Cessna 172 Validation" width="49%" />
  <img src="docs/images/c172_real_spin_3d.png" alt="3D Spin Trajectory" width="49%" />
</p>

| Metric | AeroCore C++17 (C172R) | Reference (C172R POH / Roskam) |
|---|---|---|
| **MTOW / Engine** | `1,111.3 kg` / `160 BHP @ 2400 RPM` | `2,450 lb (1,111 kg)` / `IO-360-L2A` |
| **Static Full-Throttle RPM** | **`2,071 RPM`** | `2,065 – 2,165 RPM` (POH) |
| **Cruise RPM (105 kt, 75%)** | **`2,267 RPM`** (`η = 0.78`) | `2,200 – 2,350 RPM` (POH) |
| **Lift Slope $C_{L\alpha}$** | **`+5.62 /rad`** | `+4.5 .. +5.5 /rad` |
| **Pitch Stability $C_{m\alpha}$** | **`-0.72 /rad`** | `-0.4 .. -0.7 /rad` |
| **Elevator Power $C_{m\delta e}$** | **`-0.92 /rad`** | `-0.9 .. -1.3 /rad` |
| **Directional Stability $C_{n\beta}$** | **`+0.065 /rad`** | `+0.06 .. +0.10 /rad` |
| **Clean Fuse + Gear $C_{D0}$** | **`0.0213`** | `~0.022 – 0.026` |

---

## Benchmarks (Single CPU Thread, MSVC `/O2`)

| Workload | Time / Step | Max Tick Rate |
|---|---|---|
| 6-DoF VLM + AI + Prop + Fuse (no splats) | `214.0 µs` | **4,672 Hz** |
| Full 6-DoF + Live 3D Vortex Splats (~108 splats) | `316.1 µs` | **3,163 Hz** |
| Full 6-DoF + 3D Splats + Living 3D Atmosphere | `335.6 µs` | **2,980 Hz** |
| 300-Step Koopman Lookahead (1.2 s ahead) | `24.7 µs` total | **0.08 µs/step** |

---

## Quick Start (C++17)

```bash
cd cpp
cmake -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --config Release
./build/Release/aero_benchmark   # or ./build/aero_benchmark on Linux/macOS
```

### Repository Layout

```text
AeroCore/
├── cpp/                    # Zero-dependency C++17 static library + parity benchmark
│   ├── CMakeLists.txt
│   ├── include/AeroCore/   # Modular headers + FAeroSolver
│   └── src/                # AeroSolver.cpp, main_benchmark.cpp
└── docs/images/            # Wind-tunnel, 3D wing, and spin validation plots
```

---

## Unreal Engine 5 Plugin (AeroCore Pro)

A dedicated **Unreal Engine 5.x Plugin** featuring `UAeroFlightComponent`, `AAeroAtmosphereActor`, Blueprint telemetry/controls, Niagara 3D vortex trail export, and a playable mountain demo world is in active development for **FAB (Unreal Engine Marketplace)**.

---

## Краткое описание (RU)

**AeroCore** — открытое C++17 ядро аэродинамики реального времени без внешних зависимостей (по умолчанию откалибровано под **Cessna 172R** по POH + пресет **Cessna 172S**). Включает 3D вихревую решётку VLM, 3D вихревые сплаты с зеркальным экранным эффектом, встроенную нейросеть пограничного слоя (2.7 КБ), 3D лопастной винт, 7-секционный фюзеляж с затенением хвоста, аэроупругость крыла, обледенение, плотность атмосферы (Density Altitude) и оператор Купмана для предсказания срыва. Готовый плагин для **Unreal Engine 5** готовится отдельно для **FAB**.

---

## License

Released under the [MIT License](LICENSE).
