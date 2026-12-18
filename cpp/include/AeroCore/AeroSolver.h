#pragma once
#include "AeroTypes.h"
#include "AeroViscousNN.h"
#include "AeroKoopman.h"
#include "AeroAtmosphere.h"
#include "AeroFuselage.h"

namespace AeroCore {

// Main 3D Hybrid Aerodynamic & 6-DoF Flight Dynamics Solver (Zero-Allocation Runtime)
// Safe to run inside Unreal Engine 5 Chaos Async Physics Tick at 120-240 Hz!
class FAeroSolver {
public:
    explicit FAeroSolver(const FAircraftConfig& Config = FAircraftConfig::MakeCessna172S());

    // Advance full 6-DoF aircraft state by dt [s] (RK2 rigid body + VLM + AI decambering + 3D Splats)
    // Pass Atmos != nullptr to sample spatially varying 3D wind/thermals/ridge rotors per wing strip!
    FAeroTelemetry Step(
        FAircraftState& State,
        const FAircraftControls& Controls,
        const FEnvironmentWind& Wind,
        float Dt,
        bool bEnableVortexSplats = true,
        const FAtmosphereField* Atmos = nullptr,
        float SimTimeSec = 0.0f) noexcept;

    // Evaluate instantaneous aerodynamic forces/moments without advancing state (for trim & derivatives)
    FAeroTelemetry EvaluateAeroOnly(
        FAircraftState& State,
        const FAircraftControls& Controls,
        const FEnvironmentWind& Wind,
        float Dt = 0.0f,
        bool bEnableVortexSplats = false,
        const FAtmosphereField* Atmos = nullptr,
        float SimTimeSec = 0.0f) noexcept;

    // Reset active 3D vortex splat wake buffer
    void ClearWake() noexcept { NumSplats = 0; }

    // Direct read-only access to live 3D vortex splats (upload straight to UE5 Niagara StructuredBuffer!)
    const FVortexSplat3D* GetSplats() const noexcept { return Splats; }
    int GetNumSplats() const noexcept { return NumSplats; }

    // Wing reference metrics
    float GetWingArea() const noexcept { return WingArea; }
    float GetWingMAC() const noexcept { return WingMAC; }
    float GetWingAspectRatio() const noexcept { return WingAR; }
    const FAircraftConfig& GetConfig() const noexcept { return Cfg; }

private:
    static constexpr int kPolarPts = 161; // -20 .. +60 deg in 0.5 deg steps

    void PrecomputeSectionPolarFromAI() noexcept;
    void PrecomputeWingVLM() noexcept;

    void QuerySection(float AlphaRad, float& ClPot, float& ClSep, float& Xi, float& FSep, float& Cd, float& Cm) const noexcept;
    void ComputeWingNormals(float dL, float dR, float FlapDeg, float ElasticTipTwistDeg, Vec3 OutN0[kWingRings]) const noexcept;
    void BuildAIC(const Vec3 N0[kWingRings], const Vec3& Ew, float Lw, float OutAIC[kWingRings][kWingRings],
                  Vec3 OutAttA[kWingStrips], Vec3 OutAttB[kWingStrips], Vec3 OutAttC[kWingStrips], Vec3 OutAttD[kWingStrips]) const noexcept;
    void SolveLU48(float A[kWingRings][kWingRings], int Pivot[kWingRings]) const noexcept;
    void BackSubLU48(const float LU[kWingRings][kWingRings], const int Pivot[kWingRings],
                     const float Rhs[kWingRings], float Sol[kWingRings]) const noexcept;

    static void SymTailPolar(float AlphaRad, float AR, float& OutCl, float& OutCd) noexcept;
    static Vec3 BiotSavartSegmentUnit(const Vec3& Q, const Vec3& SA, const Vec3& SB, float Rc) noexcept;
    void CoalesceFarSplats3D(const Vec3& AircraftPosE, float MergeDistSq) noexcept;

    FAircraftConfig Cfg;

    // Precomputed 2D AI section polar tables (NACA 2412 from EvalViscousSurrogate)
    float PolarAlphaDeg[kPolarPts] = {};
    float PolarClPot[kPolarPts]    = {};
    float PolarClSep[kPolarPts]    = {};
    float PolarXi[kPolarPts]       = {};
    float PolarFSep[kPolarPts]     = {};
    float PolarCd[kPolarPts]       = {};
    float PolarCm[kPolarPts]       = {};
    float PolarClStatic[kPolarPts] = {};

    // Precomputed 3D Wing VLM geometry & static unit influence matrices (48 x 48)
    Vec3  RA[kWingRings], RB[kWingRings], RC[kWingRings], RD[kWingRings], PC[kWingRings];
    int   StripOfRing[kWingRings] = {};
    float DycCol[kWingRings]      = {};
    float TwistCol[kWingRings]    = {};
    int   AilCol[kWingRings]      = {};
    bool  FlapCol[kWingRings]     = {};

    float ChordM[kWingStrips]     = {};
    float TwistM[kWingStrips]     = {};
    float YM[kWingStrips]         = {};
    float DS[kWingStrips]         = {};
    int   AilStrip[kWingStrips]   = {};
    bool  FlapStrip[kWingStrips]  = {};
    Vec3  TEL[kWingStrips], TER[kWingStrips], QC[kWingStrips];
    Vec3  TENode[kWingStrips + 1];

    float Wx[kWingRings][kWingRings] = {};
    float Wy[kWingRings][kWingRings] = {};
    float Wz[kWingRings][kWingRings] = {};

    // Horizontal tail strip points
    Vec3  HTailPosB[kHTailStrips];
    Vec3  HTailPosW[kHTailStrips];
    float HTailDS[kHTailStrips] = {};
    float HTailArea = 2.00f;
    float HTailAR   = 5.95f;
    float VTailArea = 1.15f;
    float VTailAR   = 2.46f;

    float WingArea  = 16.46f;
    float WingAR    = 7.35f;
    float WingMAC   = 1.50f;
    float DihedRad  = 0.0302f;
    float AlphaL0   = -2.07f * kDegToRad;
    float TauFlap   = 0.61f;

    // Live 3D Vortex Splat buffer (Earth NED frame)
    FVortexSplat3D Splats[kMaxSplats];
    int NumSplats = 0;
};

} // namespace AeroCore
