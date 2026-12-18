#include "AeroCore/AeroSolver.h"
#include <chrono>
#include <cstdio>
#include <cmath>

using namespace AeroCore;

int main() {
    std::printf("=== AeroCore C++17 Standalone Engine: Cessna 172R Parity & Real-Time Benchmark ===\n");
    auto tInit0 = std::chrono::high_resolution_clock::now();
    FAeroSolver Solver(FAircraftConfig::MakeCessna172R());
    auto tInit1 = std::chrono::high_resolution_clock::now();
    double initMs = std::chrono::duration<double, std::milli>(tInit1 - tInit0).count();
    std::printf("Init (64-panel AI polar + 48-ring 3D VLM precompute): %.2f ms\n", initMs);
    std::printf("Wing S = %.2f m^2, AR = %.2f, MAC = %.2f m | FAircraftState size = %zu bytes\n\n",
                Solver.GetWingArea(), Solver.GetWingAspectRatio(), Solver.GetWingMAC(), sizeof(FAircraftState));

    // --- 1. Parity Check: Stability Derivatives at Cruise (54 m/s, 1000 m) ---
    FEnvironmentWind Wind;
    auto evalAt = [&](float aoaDeg, float betaDeg, float deDeg, float p, float q, float r) {
        FAircraftState S;
        float a = aoaDeg * kDegToRad, b = betaDeg * kDegToRad;
        S.PosEarthNED = {0.0f, 0.0f, -1000.0f};
        S.VelBody = {54.0f * std::cos(a) * std::cos(b), 54.0f * std::sin(b), 54.0f * std::sin(a) * std::cos(b)};
        S.OmegaBody = {p, q, r};
        S.Orientation = Quat::FromEulerZYX(0.0f, a, 0.0f);
        FAircraftControls C; C.ElevatorDeg = deDeg; C.Throttle = 0.72f;
        return Solver.EvaluateAeroOnly(S, C, Wind, 0.0f, false);
    };

    auto tAp = evalAt(3.0f, 0.0f, 0.0f, 0, 0, 0);
    auto tAm = evalAt(1.0f, 0.0f, 0.0f, 0, 0, 0);
    auto tEp = evalAt(2.0f, 0.0f,  2.0f, 0, 0, 0);
    auto tEm = evalAt(2.0f, 0.0f, -2.0f, 0, 0, 0);
    auto tBp = evalAt(2.0f,  2.0f, 0.0f, 0, 0, 0);
    auto tBm = evalAt(2.0f, -2.0f, 0.0f, 0, 0, 0);
    auto tQp = evalAt(2.0f, 0.0f, 0.0f, 0,  0.15f, 0);
    auto tQm = evalAt(2.0f, 0.0f, 0.0f, 0, -0.15f, 0);
    auto tPp = evalAt(2.0f, 0.0f, 0.0f,  0.25f, 0, 0);
    auto tPm = evalAt(2.0f, 0.0f, 0.0f, -0.25f, 0, 0);

    float CLa = (tAp.CL - tAm.CL) / (2.0f * kDegToRad);
    float Cma = (tAp.Cm - tAm.Cm) / (2.0f * kDegToRad);
    float Cme = (tEp.Cm - tEm.Cm) / (4.0f * kDegToRad);
    float Clb = (tBp.Cl - tBm.Cl) / (4.0f * kDegToRad);
    float Cnb = (tBp.Cn - tBm.Cn) / (4.0f * kDegToRad);
    float Cmq = (tQp.Cm - tQm.Cm) / (0.30f * Solver.GetWingMAC() / (2.0f * 54.0f));
    float Clp = (tPp.Cl - tPm.Cl) / (0.50f * Solver.GetConfig().WingSpan / (2.0f * 54.0f));

    std::printf("=== 1. C++ vs MATLAB/Roskam Parity Check (Cruise 54 m/s) ===\n");
    std::printf("  CL_alpha = %+6.3f /rad  (MATLAB: +5.500 | Roskam: +4.5..+5.5)\n", CLa);
    std::printf("  Cm_alpha = %+6.3f /rad  (MATLAB: -0.533 | Roskam: -0.4..-0.7)\n", Cma);
    std::printf("  Cm_q     = %+6.2f /rad  (MATLAB: -8.45  | Roskam: -10..-15)\n", Cmq);
    std::printf("  Cm_de    = %+6.3f /rad  (MATLAB: -0.909 | Roskam: -0.9..-1.3)\n", Cme);
    std::printf("  Cl_beta  = %+6.3f /rad  (MATLAB: -0.055 | Roskam: -0.08..-0.12)\n", Clb);
    std::printf("  Cl_p     = %+6.3f /rad  (MATLAB: -0.550 | Roskam: -0.4..-0.5)\n", Clp);
    std::printf("  Cn_beta  = %+6.3f /rad  (MATLAB: +0.047 | Roskam: +0.06..+0.10)\n\n", Cnb);

    // --- 2. Benchmark: 1,000 steps of Full 6-DoF VLM + AI (No Splats) ---
    FAircraftState State;
    State.PosEarthNED = {0.0f, 0.0f, -1000.0f};
    State.VelBody = {54.0f * std::cos(2.0f * kDegToRad), 0.0f, 54.0f * std::sin(2.0f * kDegToRad)};
    State.Orientation = Quat::FromEulerZYX(0.0f, 2.0f * kDegToRad, 0.0f);
    FAircraftControls Ctrl; Ctrl.Throttle = 0.72f; Ctrl.ElevatorDeg = 1.0f;

    constexpr int N_bench = 1000;
    auto t0 = std::chrono::high_resolution_clock::now();
    FAeroTelemetry lastTel;
    for (int i = 0; i < N_bench; ++i) {
        lastTel = Solver.Step(State, Ctrl, Wind, 0.008333f, false); // 120 Hz Chaos physics tick!
    }
    auto t1 = std::chrono::high_resolution_clock::now();
    double usPerStepNoSplat = std::chrono::duration<double, std::micro>(t1 - t0).count() / N_bench;

    // --- 3. Benchmark: 350 steps of 6-DoF Deep Stall & Spin WITH Live 3D Vortex Splats! ---
    Solver.ClearWake();
    FAircraftState SpinState;
    SpinState.PosEarthNED = {0.0f, 0.0f, -1200.0f};
    SpinState.VelBody = {29.5f * std::cos(9.5f * kDegToRad), 0.0f, 29.5f * std::sin(9.5f * kDegToRad)};
    SpinState.Orientation = Quat::FromEulerZYX(0.0f, 9.5f * kDegToRad, 0.0f);

    float maxAoA = 0.0f, maxRoll = 0.0f;
    constexpr int N_spin = 350;
    auto ts0 = std::chrono::high_resolution_clock::now();
    for (int k = 0; k < N_spin; ++k) {
        float tk = (k + 1) * 0.02f;
        FAircraftControls C;
        C.ElevatorDeg = -24.0f * std::min(std::max((tk - 0.15f) / 1.0f, 0.0f), 1.0f);
        C.AileronDeg  = (tk >= 1.5f && tk <= 5.5f) ? 4.0f : 0.0f;
        C.RudderDeg   = -22.0f * std::min(std::max((tk - 1.2f) / 0.4f, 0.0f), 1.0f);
        C.Throttle    = 0.05f;
        lastTel = Solver.Step(SpinState, C, Wind, 0.02f, true);
        maxAoA  = std::max(maxAoA,  lastTel.AoADeg);
        maxRoll = std::max(maxRoll, std::fabs(lastTel.RollDeg));
    }
    auto ts1 = std::chrono::high_resolution_clock::now();
    double usPerStepSplat = std::chrono::duration<double, std::micro>(ts1 - ts0).count() / N_spin;

    // --- 4. Benchmark: 300-Step Koopman Lookahead Prediction ---
    FKoopmanState KS;
    KS.Z[0] = 0.7f; KS.Z[1] = 0.01f; KS.Z[2] = -0.05f; KS.Z[3] = 0.98f;
    auto tk0 = std::chrono::high_resolution_clock::now();
    constexpr int N_krep = 1000;
    volatile float sink = 0.0f;
    for (int r = 0; r < N_krep; ++r) {
        FKoopmanState Tmp = KS;
        for (int s = 0; s < 300; ++s) {
            StepKoopman(Tmp, 12.0f + 5.0f * std::sin(0.05f * s), 10.0f, 2.0f, 38.0f);
        }
        sink = Tmp.Z[0];
    }
    auto tk1 = std::chrono::high_resolution_clock::now();
    double usKoop300 = std::chrono::duration<double, std::micro>(tk1 - tk0).count() / N_krep;
    (void)sink;

    std::printf("=== 2. Real-Time C++17 Performance Benchmarks (Single CPU Thread, MSVC /O2) ===\n");
    std::printf("  6-DoF VLM + AI (120 Hz tick, no splats) : %6.1f us/step  (%.0f Hz max!)\n",
                usPerStepNoSplat, 1e6 / usPerStepNoSplat);
    std::printf("  6-DoF VLM + AI + Live 3D Vortex Splats  : %6.1f us/step  (%d coalesced splats, %.0f Hz max!)\n",
                usPerStepSplat, lastTel.ActiveSplats, 1e6 / usPerStepSplat);
    std::printf("    -> Spin Check: Max AoA = %.1f deg | Max |Roll| = %.1f deg | Alt = %.1f m\n",
                maxAoA, maxRoll, lastTel.AltitudeM);
    std::printf("  300-Step Koopman Lookahead (1.2s ahead) : %6.1f us total (%.2f us/step!)\n\n",
                usKoop300, usKoop300 / 300.0);

    // --- 5. Living 3D Atmosphere Test: Mountain Ridge + Asymmetric Thermal + Dryden Turbulence + Splats ---
    FAtmosphereField Atmos;
    Atmos.BaseWindNED     = {10.0f, 2.0f, 0.0f}; // 10 m/s wind blowing North across the ridge
    Atmos.TurbulenceSigma = 1.8f;                // Light-moderate 3D spatial turbulence

    FTerrainRidge Ridge;
    Ridge.NorthM = 350.0f; Ridge.EastM = 0.0f;
    Ridge.HeightM = 180.0f; Ridge.HalfWidthX = 180.0f; Ridge.HalfWidthY = 500.0f;
    Atmos.AddRidge(Ridge);

    FThermalColumn Thermal;
    Thermal.NorthM = 140.0f; Thermal.EastM = 12.0f; // Slightly right of flight path -> clips right wing!
    Thermal.RadiusM = 55.0f; Thermal.PeakUpMps = 4.5f;
    Atmos.AddThermal(Thermal);

    Solver.ClearWake();
    FAircraftState EnvState;
    EnvState.PosEarthNED = {0.0f, 0.0f, -260.0f}; // 260 m MSL flying North over the 180 m ridge!
    EnvState.VelBody     = {45.0f * std::cos(3.0f * kDegToRad), 0.0f, 45.0f * std::sin(3.0f * kDegToRad)};
    EnvState.Orientation = Quat::FromEulerZYX(0.0f, 3.0f * kDegToRad, 0.0f);
    FAircraftControls EnvCtrl; EnvCtrl.Throttle = 0.65f; EnvCtrl.ElevatorDeg = 0.5f;

    float minAlt = 1e9f, maxAlt = -1e9f, maxEnvRoll = 0.0f;
    constexpr int N_env = 600; // 10 seconds at 60 Hz
    auto te0 = std::chrono::high_resolution_clock::now();
    for (int k = 0; k < N_env; ++k) {
        float simT = (k + 1) * (1.0f / 60.0f);
        auto tel = Solver.Step(EnvState, EnvCtrl, Wind, 1.0f / 60.0f, true, &Atmos, simT);
        minAlt = std::min(minAlt, tel.AltitudeM);
        maxAlt = std::max(maxAlt, tel.AltitudeM);
        maxEnvRoll = std::max(maxEnvRoll, std::fabs(tel.RollDeg));
    }
    auto te1 = std::chrono::high_resolution_clock::now();
    double usEnvStep = std::chrono::duration<double, std::micro>(te1 - te0).count() / N_env;

    std::printf("=== 3. Living 3D Atmosphere (Mountain Ridge + Thermal + 3D Turbulence + Splats) ===\n");
    std::printf("  Full 6-DoF + 3D Splats + Living Atmos   : %6.1f us/step  (%d active splats, %.0f Hz max!)\n",
                usEnvStep, Solver.GetNumSplats(), 1e6 / usEnvStep);
    std::printf("  10s Hands-Off Ridge/Thermal Response    : Alt [%.1f .. %.1f] m | Max |Roll| = %.1f deg\n\n",
                minAlt, maxAlt, maxEnvRoll);

    // --- 6. 3D Blade-Element Propeller Verification (Static, Cruise, Windmilling, P-Factor, Gyro!) ---
    const FPropellerConfig& Pcfg = Solver.GetConfig().Prop;
    auto settleProp = [&](Vec3 vRel, Vec3 omegaB, float thr) {
        float wProp = 240.0f;
        FPropellerResult r;
        for (int i = 0; i < 400; ++i) {
            r = FBladeElementPropeller::EvaluateAndStep(Pcfg, vRel, omegaB, 1.225f, thr, wProp, 0.01f);
        }
        return r;
    };

    auto rStatic   = settleProp({0.5f, 0, 0}, {0, 0, 0}, 1.0f);
    auto rCruise   = settleProp({54.0f, 0, 0}, {0, 0, 0}, 0.75f);
    auto rWindmill = settleProp({62.0f, 0, 0}, {0, 0, 0}, 0.0f); // 120 kt idle dive!
    float wClimb = 255.0f;
    auto rPFactor  = FBladeElementPropeller::EvaluateAndStep(Pcfg, {32.0f*std::cos(12.0f*kDegToRad), 0, 32.0f*std::sin(12.0f*kDegToRad)}, {0, 0, 0}, 1.225f, 1.0f, wClimb, 0.0f);
    auto rGyro     = FBladeElementPropeller::EvaluateAndStep(Pcfg, {45.0f, 0, 0}, {0, 1.0f, 0}, 1.225f, 0.8f, wClimb, 0.0f);

    std::printf("=== 4. 3D Blade-Element Propeller Verification (C172R: IO-360-L2A 160HP @ 2400 / McCauley 75x70) ===\n");
    std::printf("  Static Full Throttle   : RPM = %4.0f (POH C172R: 2065-2165) | Thrust = %+6.0f N | Swirl = %.2f rad/s\n",
                rStatic.RPM, rStatic.ThrustN, rStatic.SwirlOmegaRadS);
    std::printf("  Cruise (105kt, 75%%)    : RPM = %4.0f (POH C172R: 2200-2350) | Thrust = %+6.0f N | Eta = %.2f\n",
                rCruise.RPM, rCruise.ThrustN, rCruise.Efficiency);
    std::printf("  Idle Dive (120kt, 0%%)  : RPM = %4.0f | Thrust = %+6.0f N (WINDMILLING AIRBRAKE!)\n",
                rWindmill.RPM, rWindmill.ThrustN);
    std::printf("  P-Factor (AoA=12, 100%%): Yaw Moment Mz = %+6.1f N*m (<0 = LEFT YAW!)\n", rPFactor.MomentBody.z);
    std::printf("  Gyro Precession (q=+1) : Yaw Moment Mz = %+6.1f N*m (>0 = RIGHT YAW!)\n\n", rGyro.MomentBody.z);

    // --- 5. 7-Station 3D Fuselage & Tail Blanking Verification ---
    auto zeroSlip = [](const Vec3&, float, float) { return Vec3{0, 0, 0}; };
    auto fClean = FFuselageModel::Evaluate({54.0f, 0, 0}, {0, 0, 0}, 1.225f, Solver.GetWingArea(), 0.98f, 0.0f, zeroSlip);
    auto fSpin  = FFuselageModel::Evaluate({18.0f, 0, 22.0f}, {0, 0, 2.0f}, 1.225f, Solver.GetWingArea(), 0.10f, 1.5f, zeroSlip);
    float cd0Fuse = -fClean.ForceBody.x / (0.5f * 1.225f * 54.0f * 54.0f * Solver.GetWingArea());
    std::printf("=== 5. 7-Station 3D Fuselage & Dynamic Tail Blanking Verification ===\n");
    std::printf("  Clean Cruise Fuse+Gear CD0 : %.4f (Ref C172R: ~0.022-0.026) | eta_H=%.2f, eta_V=%.2f\n",
                cd0Fuse, fClean.HTailEtaFactor, fClean.VTailEtaFactor);
    std::printf("  Flat Spin (AoA=51, r=2r/s) : Fuse Yaw Damp Mz = %+7.1f N*m (<0 opposes spin!) | eta_H=%.2f, eta_V=%.2f | Buffet=%.2f\n\n",
                fSpin.MomentBody.z, fSpin.HTailEtaFactor, fSpin.VTailEtaFactor, fSpin.BuffetIntensity);

    // --- 6. Weather Density Altitude, Wing Icing, Aeroelasticity & Stick Hinge Load Verification ---
    FEnvironmentWind HotMtn; HotMtn.TempOffsetISAC = 25.0f; HotMtn.SeaLevelPressureHPa = 1005.0f;
    FAircraftState S_hot;
    S_hot.PosEarthNED = {0, 0, -2000.0f}; // 2000 m mountain airport!
    S_hot.VelBody = {54.0f * std::cos(3.0f*kDegToRad), 0, 54.0f * std::sin(3.0f*kDegToRad)};
    S_hot.Orientation = Quat::FromEulerZYX(0, 3.0f*kDegToRad, 0);
    FAircraftControls C_cr; C_cr.Throttle = 0.85f; C_cr.ElevatorDeg = -2.0f;
    auto tHot = Solver.EvaluateAeroOnly(S_hot, C_cr, HotMtn, 0.0f, false);

    FAircraftState S_clean, S_iced;
    S_clean.PosEarthNED = {0, 0, -1000.0f};
    S_clean.VelBody = {36.0f * std::cos(10.0f*kDegToRad), 0, 36.0f * std::sin(10.0f*kDegToRad)};
    S_clean.Orientation = Quat::FromEulerZYX(0, 10.0f*kDegToRad, 0);
    S_iced = S_clean; S_iced.IceAccretion = 0.85f;
    auto tClean10 = Solver.EvaluateAeroOnly(S_clean, C_cr, Wind, 0.0f, false);
    auto tIced10  = Solver.EvaluateAeroOnly(S_iced,  C_cr, Wind, 0.0f, false);

    FAircraftState S_pull;
    S_pull.PosEarthNED = {0, 0, -1000.0f};
    S_pull.VelBody = {62.0f * std::cos(10.0f*kDegToRad), 0, 62.0f * std::sin(10.0f*kDegToRad)};
    S_pull.Orientation = Quat::FromEulerZYX(0, 10.0f*kDegToRad, 0);
    FAircraftControls C_pull; C_pull.ElevatorDeg = -14.0f; C_pull.AileronDeg = 12.0f; C_pull.Throttle = 0.85f;
    auto tPull = Solver.EvaluateAeroOnly(S_pull, C_pull, Wind, 0.0f, false);

    std::printf("=== 6. Hardcore Aero Verification (Density Alt, Icing, Aeroelasticity, Stick Load) ===\n");
    std::printf("  Hot Mountain (2000m, ISA+25C): rho=%.3f kg/m^3 | TAS=%.1f kt vs IAS=%.1f kt | Thrust=%.0f N\n",
                tHot.AirDensityKgM3, tHot.AirspeedMps*1.94384f, tHot.IndicatedMps*1.94384f, tHot.PropThrustN);
    std::printf("  Wing Icing (AoA=10 deg)      : Clean CL=%.3f CD=%.4f Flow=%.0f%%  vs  Iced(85%%) CL=%.3f CD=%.4f Flow=%.0f%%\n",
                tClean10.CL, tClean10.CD, tClean10.MinSepFrac*100.f, tIced10.CL, tIced10.CD, tIced10.MinSepFrac*100.f);
    std::printf("  High-G Pull (120kt, AoA=10)  : Load=%.2fg | TipFlex=%+.1f cm | Stick Pitch=%.0f N, Roll=%.0f N\n",
                tPull.LoadFactorG, tPull.WingTipFlexM*100.f, tPull.StickPitchForceN, tPull.StickRollForceN);
    return 0;
}
