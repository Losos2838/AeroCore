#pragma once
#include "AeroMath.h"
#include "AeroPropeller.h"

namespace AeroCore {

// Fixed compile-time dimensions for zero-allocation stack/L1 execution
static constexpr int kWingStrips   = 16;
static constexpr int kWingChord    = 3;
static constexpr int kWingRings    = kWingStrips * kWingChord; // 48 vortex rings
static constexpr int kHTailStrips  = 6;
static constexpr int kMaxSplats    = 512;

// Pilot / Autopilot control inputs
struct FAircraftControls {
    float ElevatorDeg     = 0.0f;  // Negative = TE up = pitch UP
    float ElevatorTrimDeg = 0.0f;  // Aerodynamic trim tab offset (-15 .. +15 deg)
    float AileronDeg      = 0.0f;  // Positive = roll RIGHT (left aileron down, right up)
    float RudderDeg       = 0.0f;  // Negative = yaw LEFT
    float FlapDeg         = 0.0f;  // 0 .. 30 deg slotted landing flaps
    float Throttle        = 0.65f; // 0 .. 1
};

// Local atmospheric wind, weather (Density Altitude) & gust query
struct FEnvironmentWind {
    Vec3  WindEarthNED        = {0.0f, 0.0f, 0.0f}; // Ambient wind vector in Earth NED [m/s]
    float GroundAltitudeMSL   = 0.0f;               // Terrain elevation below aircraft [m]
    float TempOffsetISAC      = 0.0f;               // ISA temperature deviation [deg C] (+20 = hot summer day!)
    float SeaLevelPressureHPa = 1013.25f;           // Barometric QNH [hPa]
};

// GPU / Niagara-ready 3D Vortex Splat primitive (48 bytes, 16-byte aligned friendly)
struct alignas(16) FVortexSplat3D {
    Vec3  PosEarth;     // Center in Earth NED [m]
    float Sigma;        // Core radius [m]
    Vec3  AlphaEarth;   // Vortex strength vector Gamma*dl in Earth NED [m^3/s]
    float Age;          // Lifetime [s] (for Niagara smoke/condensation fade)
};

// Pure POD 6-DoF rigid-body + dynamic stall state (trivially copyable for rollback / prediction!)
struct FAircraftState {
    Vec3  PosEarthNED = {0.0f, 0.0f, -1000.0f}; // [North, East, Down] meters
    Vec3  VelBody     = {54.0f, 0.0f, 1.8f};    // [u, v, w] m/s (+x nose, +y right, +z down)
    Vec3  OmegaBody   = {0.0f, 0.0f, 0.0f};     // [p, q, r] rad/s
    Quat  Orientation = {1.0f, 0.0f, 0.0f, 0.0f};

    // Dynamic propeller angular velocity [rad/s] (235 rad/s ~ 2244 RPM cruise for 172R)
    float PropOmegaRad = 235.0f;

    // Wing leading-edge ice accretion (0 = clean, 1 = severe icing: earlier stall, higher drag, +mass)
    float IceAccretion = 0.0f;

    // Aeroelastic wing state (1st bending/torsion mode driven by g-load)
    float WingLoadFactorG   = 1.0f;
    float WingTipDeflectM   = 0.0f; // Positive = wingtips bent upward [m]
    float WingTipTwistDeg   = 0.0f; // Aeroelastic washout twist [deg]

    // Per-strip viscous decambering, dynamic stall lag & previous circulation (for unsteady dG/dt!)
    float Dal[kWingStrips]         = {};
    float XiLag[kWingStrips]       = {};
    float FLag[kWingStrips]        = {1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1};
    float PrevGammaTE[kWingStrips] = {};
};

// Read-only telemetry for HUD, logging, or Unreal Engine Blueprints
struct FAeroTelemetry {
    float AirspeedMps      = 0.0f; // True Airspeed (TAS) [m/s]
    float IndicatedMps     = 0.0f; // Indicated Airspeed (IAS = TAS * sqrt(rho/rho0)) [m/s]
    float AirDensityKgM3   = 1.225f;
    float AltitudeM        = 0.0f;
    float AoADeg           = 0.0f;
    float BetaDeg          = 0.0f;
    float RollDeg          = 0.0f;
    float PitchDeg         = 0.0f;
    float YawDeg           = 0.0f;
    float LoadFactorG      = 1.0f;
    float CL               = 0.0f;
    float CD               = 0.0f;
    float Cm               = 0.0f;
    float Cl               = 0.0f;
    float Cn               = 0.0f;
    float MinSepFrac       = 1.0f;
    float PropRPM          = 0.0f;
    float PropThrustN      = 0.0f;
    float BuffetLevel      = 0.0f; // 0..1 aerodynamic stall buffet intensity
    float StickPitchForceN = 0.0f; // Aerodynamic hinge force on elevator stick [N]
    float StickRollForceN  = 0.0f; // Aerodynamic hinge force on aileron wheel [N]
    float WingTipFlexM     = 0.0f; // Elastic wingtip upward bending [m]
    int   ActiveSplats     = 0;
    Vec3  ForceBody        = {};
    Vec3  MomentBody       = {};
};

// Configurable aircraft physical parameters (defaults to validated Cessna 172R Skyhawk!)
struct FAircraftConfig {
    float MassKg     = 1111.3f; // Cessna 172R MTOW: 2,450 lb (Normal Category)
    Vec3  Inertia    = {1240.0f, 1765.0f, 2580.0f};

    // Main Wing
    float WingSpan   = 11.00f;
    float RootChord  = 1.63f;
    float TipChord   = 1.13f;
    float BreakY     = 2.50f;
    float RootTwistDeg = 1.5f;
    float TipTwistDeg  = -1.5f;
    float DihedralDeg  = 1.73f;
    Vec3  WingCGOffset = {0.30f * 1.63f, 0.0f, -0.50f}; // Wing frame CG

    // Horizontal Tail (True C172S: S_h = 2.00 m^2)
    float HTailSpan  = 3.45f;
    float HTailChord = 0.58f;
    float HTailArmX  = 4.45f;
    float HTailPosZ  = -0.15f;
    float HTailIncDeg = -1.5f;
    float HTailEta   = 0.88f;
    float ElevTau    = 0.58f;

    // Vertical Tail (True C172S: S_v = 1.15 m^2)
    float VTailHeight = 1.35f;
    float VTailChord  = 0.85f;
    float VTailArmX   = 4.55f;
    float VTailPosZ   = -0.78f;
    float VTailEta    = 0.90f;
    float RudderTau   = 0.52f;

    // Fuselage & 3D Blade-Element Propeller (Cessna 172R: 160 BHP Lycoming IO-360-L2A @ 2400 RPM + McCauley 1C235/LFA7570)
    float FuseCD0    = 0.0255f;
    float FuseSideS  = 3.5f;
    FPropellerConfig Prop;

    static FAircraftConfig MakeCessna172R() noexcept { return FAircraftConfig{}; }

    static FAircraftConfig MakeCessna172S() noexcept {
        FAircraftConfig cfg;
        cfg.MassKg               = 1157.0f; // 2,550 lb
        cfg.Inertia              = {1285.0f, 1825.0f, 2667.0f};
        cfg.Prop.RadiusM         = 0.965f;  // 76 in
        cfg.Prop.GeometricPitchM = 1.58f;   // 62 in
        cfg.Prop.SpinInertiaKgM2 = 0.42f;
        cfg.Prop.MaxPowerW       = 134200.0f; // 180 BHP
        cfg.Prop.RatedRPM        = 2700.0f;
        return cfg;
    }
};

} // namespace AeroCore
