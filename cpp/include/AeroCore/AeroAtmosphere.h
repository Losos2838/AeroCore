#pragma once
#include "AeroMath.h"
#include <cmath>
#include <algorithm>

namespace AeroCore {

// Smooth rising thermal column (Earth NED: -Z is UP!)
struct FThermalColumn {
    float NorthM     = 0.0f;
    float EastM      = 0.0f;
    float RadiusM    = 60.0f;  // Core radius [m]
    float BaseAltM   = 50.0f;  // Base AGL [m]
    float TopAltM    = 1500.0f;// Cloud-base ceiling [m]
    float PeakUpMps  = 3.5f;   // Peak updraft [m/s] (positive = UP)
};

// Mountain ridge / hill obstacle that deflects wind (ridge lift + leeward rotor)
struct FTerrainRidge {
    float NorthM     = 0.0f;
    float EastM      = 0.0f;
    float HeightM    = 180.0f; // Peak height above base [m]
    float HalfWidthX = 220.0f; // Streamwise half-width [m]
    float HalfWidthY = 500.0f; // Crosswind half-length [m]
    float RotorStrength = 1.0f;// Leeward turbulence multiplier
};

// Query-driven 3D Living Atmosphere:
//   - Wind shear (atmospheric boundary layer)
//   - Divergence-free 3D spatial turbulence (Dryden-like multi-octave curl field)
//   - Terrain ridge updrafts, crest acceleration, and leeward rotor downdrafts/eddies
//   - Rising thermal columns with outer sink ring (mass conservation!)
class FAtmosphereField {
public:
    static constexpr int kMaxThermals = 16;
    static constexpr int kMaxRidges   = 16;

    // Ambient synoptic wind at RefAltM (Earth NED [m/s])
    Vec3  BaseWindNED      = {0.0f, 0.0f, 0.0f};
    float WindRefAltM      = 100.0f;
    float TurbulenceSigma  = 0.0f;   // RMS gust intensity [m/s] (0 = calm, 1.5 = light, 3.5 = moderate)
    float GroundBaseMSL    = 0.0f;

    void AddThermal(const FThermalColumn& T) noexcept {
        if (NumThermals < kMaxThermals) Thermals[NumThermals++] = T;
    }
    void AddRidge(const FTerrainRidge& R) noexcept {
        if (NumRidges < kMaxRidges) Ridges[NumRidges++] = R;
    }
    void ClearFeatures() noexcept { NumThermals = 0; NumRidges = 0; }

    // Terrain elevation MSL at (North, East)
    float SampleTerrainHeightMSL(float North, float East) const noexcept {
        float h = GroundBaseMSL;
        for (int i = 0; i < NumRidges; ++i) {
            const FTerrainRidge& R = Ridges[i];
            float dx = (North - R.NorthM) / R.HalfWidthX;
            float dy = (East  - R.EastM)  / R.HalfWidthY;
            float r2 = dx * dx + dy * dy;
            if (r2 < 9.0f) {
                h = std::max(h, GroundBaseMSL + R.HeightM * std::exp(-r2));
            }
        }
        return h;
    }

    // Query exact 3D wind vector in Earth NED [m/s] at any world position & time
    // Zero allocations, thread-safe, fast enough to call per-wing-strip at 240 Hz!
    Vec3 SampleWindNED(const Vec3& PosNED, float TimeSec) const noexcept {
        const float altMSL = -PosNED.z;
        const float terrainH = SampleTerrainHeightMSL(PosNED.x, PosNED.y);
        const float agl = std::max(1.0f, altMSL - terrainH);

        // 1. Atmospheric boundary-layer vertical wind shear (power law below 120 m AGL)
        float shear = (agl < WindRefAltM) ? std::pow(agl / WindRefAltM, 0.14f) : 1.0f;
        Vec3 wind = BaseWindNED * shear;

        // 2. Terrain Ridge Potential Deflection (Windward Updraft + Crest Speedup + Leeward Rotor)
        float windHoriz = std::hypot(BaseWindNED.x, BaseWindNED.y);
        if (NumRidges > 0 && windHoriz > 0.5f) {
            float wx = BaseWindNED.x / windHoriz;
            float wy = BaseWindNED.y / windHoriz;
            for (int i = 0; i < NumRidges; ++i) {
                const FTerrainRidge& R = Ridges[i];
                float rx = PosNED.x - R.NorthM;
                float ry = PosNED.y - R.EastM;
                // Streamwise (s) and crosswind (c) coordinates relative to ridge center
                float s =  rx * wx + ry * wy;
                float c = -rx * wy + ry * wx;
                float sn = s / R.HalfWidthX;
                float cn = c / R.HalfWidthY;
                float r2 = sn * sn + cn * cn;
                if (r2 < 12.0f) {
                    float hillH = R.HeightM * std::exp(-r2);
                    float zAbove = std::max(0.0f, altMSL - (GroundBaseMSL + hillH));
                    float zDecay = std::exp(-zAbove / std::max(R.HeightM * 1.4f, 50.0f));

                    // Terrain slope along wind: dh/ds = -2 * (s / Wx^2) * hillH
                    float slope = -2.0f * (s / (R.HalfWidthX * R.HalfWidthX)) * hillH;
                    // Windward (s < 0 -> slope > 0) produces UPdraft (-z in NED)!
                    float wVert = -windHoriz * slope * zDecay;
                    // Crest speedup (Venturi over ridge)
                    float speedup = 0.35f * (hillH / R.HalfWidthX) * zDecay;

                    wind.x += BaseWindNED.x * speedup;
                    wind.y += BaseWindNED.y * speedup;
                    wind.z += wVert;

                    // Leeward rotor zone (s > 0.3*Wx, behind ridge crest!)
                    if (sn > 0.25f && sn < 3.5f && std::fabs(cn) < 1.3f && zAbove < R.HeightM * 1.2f) {
                        float env = std::exp(-0.5f * (sn - 1.3f) * (sn - 1.3f))
                                  * std::exp(-cn * cn)
                                  * std::exp(-zAbove / std::max(R.HeightM * 0.8f, 40.0f));
                        float phase = 0.08f * s - 1.8f * TimeSec + 0.04f * c;
                        float rotorAmp = 0.42f * windHoriz * R.RotorStrength * env;
                        wind.z += rotorAmp * std::sin(phase);
                        wind.x += 0.5f * rotorAmp * std::cos(phase) * wx;
                        wind.y += 0.5f * rotorAmp * std::cos(phase) * wy;
                    }
                }
            }
        }

        // 3. Rising Thermal Columns (Mexican-hat profile: core updraft + outer ring sink)
        for (int i = 0; i < NumThermals; ++i) {
            const FThermalColumn& T = Thermals[i];
            if (altMSL < T.BaseAltM || altMSL > T.TopAltM) continue;
            float dx = PosNED.x - T.NorthM;
            float dy = PosNED.y - T.EastM;
            float r2 = (dx * dx + dy * dy) / (T.RadiusM * T.RadiusM);
            if (r2 < 6.0f) {
                float hFrac = (altMSL - T.BaseAltM) / std::max(T.TopAltM - T.BaseAltM, 10.0f);
                float hEnv = std::sin(kPi * hFrac);
                // (1 - 0.5*r^2) * exp(-0.5*r^2) integrates to 0 net vertical mass flux!
                float profile = (1.0f - 0.5f * r2) * std::exp(-0.5f * r2);
                wind.z -= T.PeakUpMps * hEnv * profile; // -Z is UP in NED!
            }
        }

        // 4. Divergence-free 3D Multi-Octave Spatial Turbulence (frozen Taylor hypothesis)
        if (TurbulenceSigma > 1e-4f) {
            Vec3 p = PosNED - BaseWindNED * TimeSec;
            // 3 spatial wavelengths (180 m, 65 m, 22 m) -> smooth roll/pitch/yaw gust gradients!
            auto wave = [&](float k, float ph) -> Vec3 {
                float sx = std::sin(k * p.x + ph),      cx = std::cos(k * p.x + ph);
                float sy = std::sin(k * p.y + ph*1.7f), cy = std::cos(k * p.y + ph*1.7f);
                float sz = std::sin(k * p.z + ph*2.3f), cz = std::cos(k * p.z + ph*2.3f);
                // Curl-like zero-divergence combination
                return {cy * sz - cz * sy, cz * sx - cx * sz, cx * sy - cy * sx};
            };
            Vec3 turb = wave(0.035f, 0.4f) * 0.55f
                      + wave(0.095f, 1.9f) * 0.30f
                      + wave(0.280f, 3.7f) * 0.15f;
            wind += turb * (TurbulenceSigma * 0.85f);
        }

        return wind;
    }

private:
    FThermalColumn Thermals[kMaxThermals];
    FTerrainRidge  Ridges[kMaxRidges];
    int NumThermals = 0;
    int NumRidges   = 0;
};

} // namespace AeroCore
