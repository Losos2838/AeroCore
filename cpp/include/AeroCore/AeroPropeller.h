#pragma once
#include "AeroMath.h"
#include <cmath>
#include <algorithm>

namespace AeroCore {

// Detailed 3D Azimuthal Blade-Element Momentum Theory (BEMT) Propeller Output
struct FPropellerResult {
    Vec3  ForceBody       = {};     // [Thrust (+x), Normal/Side force (+y, +z)] in Body frame [N]
    Vec3  MomentBody      = {};     // [Reaction roll torque, P-factor & Gyro pitch/yaw] in Body frame [N*m]
    float ThrustN         = 0.0f;   // Axial thrust (+ forward, <0 = windmilling airbrake!)
    float AeroTorqueNm    = 0.0f;   // Aerodynamic drag torque resisting rotation [N*m]
    float EngineTorqueNm  = 0.0f;   // Shaft torque from Lycoming IO-360 engine [N*m]
    float RPM             = 0.0f;   // Instantaneous propeller RPM
    float AxialSlipMps    = 0.0f;   // Far-wake axial velocity increment dV_x [m/s]
    float SwirlOmegaRadS  = 0.0f;   // Helical slipstream angular rate (+CW from cockpit) [rad/s]
    float Efficiency      = 0.0f;   // Propulsive efficiency eta = T*V / P_shaft
};

// Configurable Fixed-Pitch Propeller + Naturally Aspirated Piston Engine
// Defaults match Cessna 172R: Lycoming IO-360-L2A (160 BHP @ 2400 RPM) + McCauley 1C235/LFA7570 (75" dia, 70" pitch)
struct FPropellerConfig {
    int   NumBlades       = 2;
    float RadiusM         = 0.9525f;    // 75 in diameter -> 0.9525 m radius (McCauley 1C235/LFA7570)
    float HubRadiusFrac   = 0.18f;      // Spinner radius / R
    float GeometricPitchM = 1.778f;     // 70 in geometric pitch (loads IO-360-L2A to ~2120 static / ~2280 cruise RPM!)
    float MaxChordM       = 0.192f;     // Mid-blade chord [m] (~7.5 in wide-chord McCauley 1C235/LFA7570)
    float SpinInertiaKgM2 = 0.40f;      // Polar moment of inertia I_prop (blades + spinner + flywheel)
    Vec3  HubPosBody      = {2.25f, 0.0f, -0.05f}; // Propeller hub position relative to CG [m]
    float SpinDir         = 1.0f;       // +1 = Clockwise viewed from cockpit (standard US Lycoming)

    // Piston engine (Lycoming IO-360-L2A derated for 172R: 160 BHP = 119.31 kW @ 2400 RPM)
    float MaxPowerW       = 119312.0f;
    float RatedRPM        = 2400.0f;
    float IdleRPM         = 650.0f;
    float FrictionTorque  = 22.0f;      // Internal engine compression/friction braking at idle [N*m]
};

class FBladeElementPropeller {
public:
    static constexpr int kRadialPts  = 5; // 5 radial blade stations
    static constexpr int kAzimuthPts = 4; // 4 azimuthal quadrants (0=Top, 90=Right, 180=Bot, 270=Left)

    // Evaluates 3D forces, moments (P-factor, gyro precession, reaction torque, windmilling),
    // and helical slipstream; advances PropOmegaRad if Dt > 0!
    static FPropellerResult EvaluateAndStep(
        const FPropellerConfig& P,
        const Vec3& VelRelBody,
        const Vec3& OmegaBody,
        float Rho,
        float Throttle,
        float& InOutPropOmegaRad,
        float Dt) noexcept
    {
        FPropellerResult Out;
        const float thr = std::max(0.0f, std::min(1.0f, Throttle));
        const float omegaP = std::max(InOutPropOmegaRad, 35.0f); // rad/s (never zero)
        const float spinSign = P.SpinDir;                        // +1 = CW from cockpit (+x axis)

        // Hub airspeed in Body frame (including aircraft angular rate omega x r_hub!)
        const Vec3 vHub = VelRelBody + OmegaBody.Cross(P.HubPosBody);
        const float Va_raw = vHub.x; // Forward axial speed into disk [m/s]
        const float R = P.RadiusM;
        const float diskArea = kPi * R * R;

        // First-pass momentum axial inflow estimate vi (stabilizes static & low-speed BEMT)
        const float sigAir = Rho / 1.225f;
        const float ratedOmega = P.RatedRPM * (2.0f * kPi / 60.0f);
        // Naturally aspirated piston engine torque curve: peaks near rated RPM, lapses with air density
        const float rpmFrac = omegaP / ratedOmega;
        const float maxTorque = (P.MaxPowerW / ratedOmega) * std::pow(sigAir, 1.05f);
        // Idle friction drag when throttle is closed; smooth governor cap above 2750 RPM
        const float engTorque = thr * maxTorque * (0.85f + 0.30f * std::min(rpmFrac, 1.05f) - 0.15f * rpmFrac * rpmFrac)
                              - (1.0f - thr) * P.FrictionTorque * std::min(rpmFrac, 1.2f)
                              - std::max(0.0f, rpmFrac - 1.02f) * 800.0f;

        // Estimate induced axial inflow vi from momentum theory (2 fixed-point iterations)
        float vi = 0.0f;
        if (thr > 0.02f) {
            float T_est = std::cbrt(2.0f * Rho * diskArea * std::max(0.70f * std::max(engTorque, 0.0f) * omegaP, 1.0f)
                                    * std::max(0.70f * std::max(engTorque, 0.0f) * omegaP, 1.0f));
            float Va_pos = std::max(Va_raw, 0.0f);
            vi = 0.5f * (-Va_pos + std::sqrt(Va_pos * Va_pos + 2.0f * T_est / (Rho * diskArea)));
        }

        // Azimuth angles: 0=Top (-z), 90=Right (+y), 180=Bottom (+z), 270=Left (-y)
        static constexpr float kCosPsi[kAzimuthPts] = { 1.0f,  0.0f, -1.0f,  0.0f };
        static constexpr float kSinPsi[kAzimuthPts] = { 0.0f,  1.0f,  0.0f, -1.0f };

        const float rMin = P.HubRadiusFrac * R;
        const float dr   = (R - rMin) / float(kRadialPts);
        const float bladeWeight = float(P.NumBlades) / float(kAzimuthPts);

        Vec3 totalForce = {};
        Vec3 totalMomentAboutHub = {};
        float totalAeroTorque = 0.0f;
        float sumSwirlMom = 0.0f;

        for (int ir = 0; ir < kRadialPts; ++ir) {
            const float r = rMin + (float(ir) + 0.5f) * dr;
            const float rFrac = r / R;

            // Realistic McCauley blade chord taper (widest near 55% radius, tapers at tip)
            const float chord = P.MaxChordM * (0.48f + 1.15f * rFrac - 0.85f * rFrac * rFrac);
            // Geometric blade pitch angle beta(r) = atan(Pitch / (2*pi*r))
            const float betaBlade = std::atan(P.GeometricPitchM / (2.0f * kPi * r));
            // Prandtl tip-loss factor F_tip
            const float fTipArg = 0.5f * float(P.NumBlades) * (1.0f - rFrac) / std::max(rFrac * std::sin(std::max(betaBlade, 0.12f)), 0.08f);
            const float tipLoss = (2.0f / kPi) * std::acos(std::min(1.0f, std::exp(-std::min(fTipArg, 20.0f))));

            for (int ia = 0; ia < kAzimuthPts; ++ia) {
                // Unit radial vector e_r in Body frame (+y right, +z down):
                //   psi=0 (Top): e_r = (0, 0, -1),  e_t (CW spin) = (0, +1, 0)
                //   psi=90 (Right): e_r = (0, +1, 0), e_t (CW spin) = (0, 0, +1) [descending!]
                const float cp = kCosPsi[ia];
                const float sp = kSinPsi[ia];
                const Vec3 eRad  = {0.0f, sp, -cp};
                const Vec3 eTang = {0.0f, spinSign * cp, spinSign * sp};

                // Local airspeed at blade element due to translation + crossflow (AoA & sideslip!)
                // Note: crossflow velocity of air relative to blade is -vHub along eTang!
                // Wait: if aircraft has +w (positive AoA, moving down), air comes UP (-z),
                // so on the descending right blade (eTang = +z), blade moves INTO the upward air -> HIGHER Vt!
                // Mathematically: blade velocity in air is (omegaP * r * eTang + vHub),
                // so tangential air speed opposing blade motion is:
                const float Vt = omegaP * r + vHub.Dot(eTang);
                const float Va = Va_raw + vi;

                const float W2 = Va * Va + Vt * Vt;
                const float W  = std::sqrt(std::max(W2, 1.0f));
                const float phi = std::atan2(Va, std::max(Vt, 1.0f)); // Inflow helix angle
                const float alpha = betaBlade - phi;                  // Local blade angle of attack!

                // Clark-Y / RAF-6 2D blade section polar (-180 .. +180 deg, handles windmilling & stall!)
                float cl, cd;
                BladeSectionPolar(alpha, cl, cd);
                cl *= tipLoss;

                const float qLoc = 0.5f * Rho * W2;
                const float dArea = chord * dr * bladeWeight;
                const float dL = qLoc * dArea * cl;
                const float dD = qLoc * dArea * cd;

                const float cPhi = std::cos(phi);
                const float sPhi = std::sin(phi);

                // Axial force (+x forward thrust; <0 = windmilling drag!)
                const float dT = dL * cPhi - dD * sPhi;
                // Tangential drag force opposing blade rotation (along -eTang)
                const float dQforce = dL * sPhi + dD * cPhi;

                const Vec3 dF = Vec3{dT, 0.0f, 0.0f} - eTang * dQforce;
                const Vec3 rArm = eRad * r;

                totalForce += dF;
                totalMomentAboutHub += rArm.Cross(dF);
                totalAeroTorque += r * dQforce;
                sumSwirlMom += r * dQforce;
            }
        }

        // Exact Gyroscopic Precession Moment: M_gyro = -omega_body x (I_prop * omega_prop_vec)
        // For CW prop (+x): H_prop = {+spinSign * I_prop * omegaP, 0, 0}
        // Pull nose UP (+q) -> -({0,q,0} x {H,0,0}) = {0, 0, +q*H} -> nose precesses RIGHT (+yaw)!
        const Vec3 H_prop = {spinSign * P.SpinInertiaKgM2 * omegaP, 0.0f, 0.0f};
        const Vec3 M_gyro = -OmegaBody.Cross(H_prop);

        // Reaction roll torque: aerodynamic torque resists CW spin -> rolls airframe CCW (-x)
        // (Already partially inside totalMomentAboutHub.x from -eTang*dQforce! Let's check sign:
        //  rArm x (-eTang * dQ) = (eRad x (-eTang)) * r * dQ = {-spinSign * r * dQ, 0, 0} -> ALREADY EXACT!!)
        // Total moment about Aircraft CG = M_about_hub + r_hub x F_prop + M_gyro!
        Out.ForceBody      = totalForce;
        Out.MomentBody     = totalMomentAboutHub + P.HubPosBody.Cross(totalForce) + M_gyro;
        Out.ThrustN        = totalForce.x;
        Out.AeroTorqueNm   = totalAeroTorque;
        Out.EngineTorqueNm = engTorque;

        // Integrate propeller RPM dynamically if Dt > 0
        if (Dt > 0.0f) {
            const float dOmega = (engTorque - totalAeroTorque) / P.SpinInertiaKgM2;
            const float minOmega = P.IdleRPM * (2.0f * kPi / 60.0f);
            const float maxOmega = (P.RatedRPM * 1.12f) * (2.0f * kPi / 60.0f);
            InOutPropOmegaRad = std::max(minOmega, std::min(maxOmega, InOutPropOmegaRad + dOmega * Dt));
        }
        Out.RPM = InOutPropOmegaRad * (60.0f / (2.0f * kPi));

        // Slipstream axial increment (far wake ~ 2*vi) and angular swirl rate (from angular momentum flux!)
        const float T_pos = std::max(Out.ThrustN, 0.0f);
        const float Va_pos = std::max(Va_raw, 0.5f);
        const float vi_final = 0.5f * (-Va_pos + std::sqrt(Va_pos * Va_pos + 2.0f * T_pos / (Rho * diskArea)));
        Out.AxialSlipMps = 1.65f * vi_final;

        // Angular momentum conservation in slipstream tube: Q_aero = (rho * A * V_slip) * (0.5 * R^2 * w_swirl)
        const float V_slip = Va_pos + Out.AxialSlipMps;
        const float denom = std::max(Rho * diskArea * V_slip * 0.5f * R * R, 0.5f);
        Out.SwirlOmegaRadS = spinSign * std::max(sumSwirlMom, 0.0f) / denom;

        const float P_shaft = std::max(totalAeroTorque * omegaP, 1.0f);
        Out.Efficiency = (Out.ThrustN * Va_raw) / P_shaft;
        return Out;
    }

private:
    static void BladeSectionPolar(float AlphaRad, float& OutCl, float& OutCd) noexcept {
        // Clark-Y cambered propeller blade section (zero-lift at -3.2 deg, stall around +15/-12 deg)
        const float aEff = AlphaRad + 3.2f * kDegToRad;
        const float absA = std::fabs(aEff);
        const float stallDeg = (aEff >= 0.0f) ? 15.5f : 12.5f;
        const float blend = 1.0f / (1.0f + std::exp((absA - stallDeg * kDegToRad) / (2.5f * kDegToRad)));

        const float clLin = 5.85f * aEff;
        const float clSep = 1.85f * std::sin(aEff) * std::cos(aEff);
        OutCl = blend * clLin + (1.0f - blend) * clSep;

        const float sa = std::sin(aEff);
        OutCd = 0.011f + 0.015f * OutCl * OutCl + (1.0f - blend) * 2.60f * sa * sa;
    }
};

} // namespace AeroCore
