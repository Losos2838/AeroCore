#pragma once
#include "AeroMath.h"
#include <cmath>
#include <algorithm>

namespace AeroCore {

struct FFuselageResult {
    Vec3  ForceBody       = {};     // Total fuselage + gear + struts aerodynamic force [N]
    Vec3  MomentBody      = {};     // Total fuselage aerodynamic moment about CG [N*m]
    float HTailEtaFactor  = 0.88f;  // Dynamic pressure efficiency at H-tail (drops in wing/fuse wake!)
    float VTailEtaFactor  = 0.90f;  // Dynamic pressure efficiency at V-tail (blanked in deep flat spin!)
    float BuffetIntensity = 0.0f;   // 0..1 aerodynamic tail buffet intensity when wing root stalls
};

struct FFuselageStation {
    float PosX;     // Axial station relative to CG [m] (+x nose, -x tail)
    float PosZ;     // Vertical centerline offset relative to CG [m] (+z down)
    float Length;   // Axial length dL [m]
    float Width;    // Local fuselage width [m]
    float Height;   // Local fuselage height [m]
    float dAreaDx;  // Axial cross-sectional area gradient dA/dx [m] (for Munk slender-body theory)
    float CdCrossY; // Lateral crossflow drag coeff (higher for flat cabin sides, lower for round tail)
    float CdCrossZ; // Vertical crossflow drag coeff
};

// 7-Station 3D Fuselage + Fixed Gear/Struts + Dynamic Tail Blanking Model (Cessna 172R/S)
class FFuselageModel {
public:
    static constexpr int kNumStations = 7;

    // Evaluates exact 3D multi-station fuselage forces, nonlinear flat-spin damping,
    // slender-body Munk moments, fixed gear/strut drag, and dynamic tail blanking!
    template <typename SlipstreamFn>
    static FFuselageResult Evaluate(
        const Vec3& VelRelBody,
        const Vec3& OmegaBody,
        float Rho,
        float WingArea,
        float WingRootAttachment, // 0..1 (1 = attached, <0.5 = stalled wing root!)
        float SimTimeSec,
        SlipstreamFn&& EvalSlipstreamAirB) noexcept
    {
        // Real Cessna 172S fuselage stations (nose cowling +2.0 m to tailcone -4.5 m)
        static constexpr FFuselageStation kStations[kNumStations] = {
            // PosX,   PosZ,   Len,   Width, Height, dA/dx,  CdY,   CdZ
            {  1.85f,  0.02f, 0.70f, 0.92f, 0.88f,  0.65f, 0.75f, 0.75f }, // Engine cowling (expanding)
            {  1.05f, -0.05f, 0.90f, 1.15f, 1.18f,  0.35f, 0.95f, 0.90f }, // Firewall & windshield
            {  0.10f, -0.08f, 1.00f, 1.18f, 1.28f,  0.00f, 1.10f, 1.00f }, // Front/mid cabin (boxy)
            { -0.90f, -0.05f, 1.00f, 1.10f, 1.18f, -0.22f, 1.00f, 0.95f }, // Rear cabin / baggage
            { -1.95f, -0.02f, 1.10f, 0.85f, 0.92f, -0.28f, 0.80f, 0.80f }, // Forward tailcone
            { -3.10f, -0.06f, 1.20f, 0.56f, 0.64f, -0.20f, 0.70f, 0.70f }, // Mid tailcone
            { -4.25f, -0.10f, 1.10f, 0.30f, 0.42f, -0.14f, 0.65f, 0.65f }  // Aft tailcone
        };

        FFuselageResult Out;
        const float Vmag = std::max(VelRelBody.Length(), 1.0f);
        const float qInf = 0.5f * Rho * Vmag * Vmag;
        const float aoaB = std::atan2(VelRelBody.z, std::max(std::fabs(VelRelBody.x), 0.5f));
        const float betaB = std::asin(std::max(-1.0f, std::min(1.0f, VelRelBody.y / Vmag)));

        Vec3 totalF = {};
        Vec3 totalM = {};

        for (int i = 0; i < kNumStations; ++i) {
            const FFuselageStation& S = kStations[i];
            const Vec3 rB = {S.PosX, 0.0f, S.PosZ};

            // Local 3D airflow velocity at this fuselage station (includes omega x r + prop slipstream!)
            const float slipDecay = (S.PosX > 0.0f) ? 0.90f : 0.55f;
            Vec3 vAirB = -(VelRelBody + OmegaBody.Cross(rB)) + EvalSlipstreamAirB(rB, slipDecay, 0.30f);

            const float uAx = -vAirB.x; // Axial flow speed (+ forward into nose)
            const float vLat = vAirB.y; // Lateral airflow (+ right)
            const float wVert = vAirB.z;// Vertical airflow (+ down)

            // 1. Munk Slender-Body Potential Force: F_pot = rho * uAx * (dA/dx) * v_cross * dL
            //    Positive dA/dx at nose creates real destabilizing pitch/yaw moment;
            //    viscous attenuation reduces aft tailcone recovery (empirical factor 0.45 on negative dA/dx)
            const float kMunk = (S.dAreaDx >= 0.0f) ? 0.85f : 0.32f;
            const float munkScale = kMunk * Rho * std::max(uAx, 0.0f) * S.dAreaDx * S.Length;
            // Wait: if aircraft pitches UP (+w_body -> vAirB.z < 0), upward force (-z) is along vAirB.z!
            const float fyMunk = munkScale * vLat;
            const float fzMunk = munkScale * wVert;

            // 2. Nonlinear 3D Crossflow Drag (handles 0..90 deg AoA/Beta & flat-spin yaw/pitch damping!)
            const float qCrossY = 0.5f * Rho * S.CdCrossY * (S.Height * S.Length);
            const float qCrossZ = 0.5f * Rho * S.CdCrossZ * (S.Width  * S.Length);
            const float fyCross = qCrossY * vLat  * std::fabs(vLat);
            const float fzCross = qCrossZ * wVert * std::fabs(wVert);

            // 3. Axial skin-friction & form drag distributed along wetted surface
            const float perim = 2.0f * (S.Width + S.Height) * 0.88f;
            const float swet  = perim * S.Length;
            const float qAx   = 0.5f * Rho * vAirB.x * std::fabs(vAirB.x);
            const float fxDrag = 0.0052f * swet * qAx; // Points along vAirB.x (-x aft!)

            const Vec3 Fi = {fxDrag, fyMunk + fyCross, fzMunk + fzCross};
            totalF += Fi;
            totalM += rB.Cross(Fi);
        }

        // 4. Fixed Tricycle Landing Gear + Wing Struts Parasite Drag (applied at real 3D CG offsets!)
        //    C172S fixed gear + fairings + struts account for ~0.0155 of total CD0
        const Vec3 eDrag0 = VelRelBody * (-1.0f / Vmag);
        const Vec3 Fgear  = eDrag0 * (qInf * WingArea * 0.0145f);
        const Vec3 rGearB = {0.10f, 0.0f, 1.05f}; // Gear hangs ~1.05 m below CG -> slight nose-down drag moment
        totalF += Fgear;
        totalM += rGearB.Cross(Fgear);

        // 5. Dynamic Tail Blanking (Stalled Wing Wake & Fuselage Blanking in Deep Stall / Flat Spin!)
        const float stallSeverity = std::max(0.0f, std::min(1.0f, (0.85f - WingRootAttachment) / 0.75f));
        const float aoaDeg = aoaB * kRadToDeg;

        // H-tail loses dynamic pressure when stalled wing wake sweeps across it (AoA ~ 14..38 deg)
        const float htWakeGauss = std::exp(-0.5f * ((aoaDeg - 24.0f) / 10.5f) * ((aoaDeg - 24.0f) / 10.5f));
        Out.HTailEtaFactor = 0.88f * (1.0f - 0.48f * stallSeverity * htWakeGauss);

        // V-tail (rudder) gets blanked by H-tail & aft fuselage at high AoA (> 22 deg, classic flat-spin blanking!)
        const float vtBlankRamp = std::max(0.0f, std::min(1.0f, (std::fabs(aoaDeg) - 20.0f) / 30.0f));
        const float sideUnblank = std::min(0.35f, std::fabs(betaB) * 0.8f); // Sideslip partially exposes fin
        Out.VTailEtaFactor = 0.90f * (1.0f - std::max(0.0f, 0.55f * vtBlankRamp - sideUnblank));

        // 6. Pre-stall & Deep-Stall Aerodynamic Tail Buffeting (physical multi-harmonic turbulence shake!)
        Out.BuffetIntensity = stallSeverity * (0.4f + 0.6f * htWakeGauss);
        if (Out.BuffetIntensity > 0.05f && SimTimeSec > 0.0f) {
            const float amp = Out.BuffetIntensity * qInf * WingArea * 0.014f;
            const float s1 = std::sin(38.0f * SimTimeSec) + 0.6f * std::sin(61.0f * SimTimeSec + 1.2f);
            const float s2 = std::sin(47.0f * SimTimeSec + 0.7f) + 0.5f * std::cos(73.0f * SimTimeSec);
            totalM += Vec3{amp * 0.8f * s2, amp * 1.4f * s1, amp * 0.6f * s2};
        }

        Out.ForceBody  = totalF;
        Out.MomentBody = totalM;
        return Out;
    }
};

} // namespace AeroCore
