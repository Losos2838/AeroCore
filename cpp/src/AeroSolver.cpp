#include "AeroCore/AeroSolver.h"
#include <cmath>
#include <algorithm>
#include <cstring>

namespace AeroCore {

namespace {

inline float FastSign(float x) noexcept {
    return (x > 0.0f) ? 1.0f : ((x < 0.0f) ? -1.0f : 0.0f);
}

inline float Clamp(float v, float lo, float hi) noexcept {
    return std::max(lo, std::min(hi, v));
}

inline int ClampInt(int v, int lo, int hi) noexcept {
    return std::max(lo, std::min(hi, v));
}

// High-order Winckelmans-Leonard algebraic 3D Biot-Savart smoothing factor:
//   f(r, sigma) = -(1 / 4*pi) * (r^2 + 2.5*sigma^2) / (r^2 + sigma^2)^(5/2)
// Zero erff(), zero exp(), C-infinity smooth at r=0, exact 1/r^3 far-field!
inline float WinckelmansFactor(float r2, float sigma2) noexcept {
    constexpr float kInv4Pi = -0.07957747154594767f;
    float d2 = r2 + sigma2;
    float invD = 1.0f / std::sqrt(d2);
    float invD2 = invD * invD;
    float invD5 = invD2 * invD2 * invD;
    return kInv4Pi * (r2 + 2.5f * sigma2) * invD5;
}

// Fast 64-panel closed NACA 2412 Hess-Smith solver used ONCE in constructor to populate AI section polar
void BuildNaca2412HessSmithPolar(
    float U,
    float OutAlphaDeg[161],
    float OutClPot[161],
    float OutClSep[161],
    float OutXi[161],
    float OutFSep[161],
    float OutCd[161],
    float OutCm[161],
    float OutClStatic[161]) noexcept
{
    constexpr int Nh = 32;
    constexpr int N  = 64;
    constexpr float c = 1.5f;
    constexpr float nu = 1.48e-5f;

    float xb[N + 1], yb[N + 1];
    float xu[Nh + 1], yu[Nh + 1], xl[Nh + 1], yl[Nh + 1];
    for (int i = 0; i <= Nh; ++i) {
        float beta = kPi * float(i) / float(Nh);
        float xc = 0.5f * (1.0f - std::cos(beta));
        float yc, dyc;
        if (xc < 0.4f) {
            yc  = (0.02f / 0.16f) * (0.8f * xc - xc * xc);
            dyc = (0.04f / 0.16f) * (0.4f - xc);
        } else {
            yc  = (0.02f / 0.36f) * (0.2f + 0.8f * xc - xc * xc);
            dyc = (0.04f / 0.36f) * (0.4f - xc);
        }
        float yt = 5.0f * 0.12f * (0.2969f * std::sqrt(xc) - 0.1260f * xc
                   - 0.3516f * xc * xc + 0.2843f * xc * xc * xc - 0.1036f * xc * xc * xc * xc);
        float th = std::atan(dyc);
        xu[i] = (xc - yt * std::sin(th)) * c;
        yu[i] = (yc + yt * std::cos(th)) * c;
        xl[i] = (xc + yt * std::sin(th)) * c;
        yl[i] = (yc - yt * std::cos(th)) * c;
    }
    for (int i = 0; i <= Nh; ++i) {
        xb[i] = xl[Nh - i];
        yb[i] = yl[Nh - i];
    }
    for (int i = 1; i <= Nh; ++i) {
        xb[Nh + i] = xu[i];
        yb[Nh + i] = yu[i];
    }
    xb[0] = c; yb[0] = 0.0f; xb[N] = c; yb[N] = 0.0f;

    float L[N], tx[N], ty[N], nx[N], ny[N], xcm[N], ycm[N];
    float perim = 0.0f;
    for (int i = 0; i < N; ++i) {
        float dx = xb[i + 1] - xb[i];
        float dy = yb[i + 1] - yb[i];
        L[i] = std::sqrt(dx * dx + dy * dy);
        tx[i] = dx / L[i]; ty[i] = dy / L[i];
        nx[i] = -ty[i];    ny[i] = tx[i];
        xcm[i] = 0.5f * (xb[i] + xb[i + 1]);
        ycm[i] = 0.5f * (yb[i] + yb[i + 1]);
        perim += L[i];
    }

    static double Am[N + 1][N + 1];
    static float  Atq[N][N], Atg[N];
    std::memset(Am, 0, sizeof(Am));
    std::memset(Atg, 0, sizeof(Atg));

    for (int i = 0; i < N; ++i) {
        double ang = 0.0, atg = 0.0;
        for (int j = 0; j < N; ++j) {
            float uq, vq, ug, vg;
            if (i == j) {
                uq = 0.0f; vq = 0.5f; ug = -0.5f; vg = 0.0f;
            } else {
                float ddx = xcm[i] - xb[j], ddy = ycm[i] - yb[j];
                float X =  ddx * tx[j] + ddy * ty[j];
                float Y = -ddx * ty[j] + ddy * tx[j];
                float r1 = std::sqrt(X * X + Y * Y);
                float r2 = std::sqrt((X - L[j]) * (X - L[j]) + Y * Y);
                float bij = std::atan2(Y, X - L[j]) - std::atan2(Y, X);
                if (bij >  kPi) bij -= 2.0f * kPi;
                if (bij < -kPi) bij += 2.0f * kPi;
                float lr = std::log(std::max(r1, 1e-12f) / std::max(r2, 1e-12f));
                uq =  lr / (2.0f * kPi); vq = bij / (2.0f * kPi);
                ug = -bij / (2.0f * kPi); vg = lr / (2.0f * kPi);
            }
            float uxq = uq * tx[j] - vq * ty[j], uyq = uq * ty[j] + vq * tx[j];
            float uxg = ug * tx[j] - vg * ty[j], uyg = ug * ty[j] + vg * tx[j];
            Am[i][j]  = double(uxq * nx[i] + uyq * ny[i]);
            Atq[i][j] = uxq * tx[i] + uyq * ty[i];
            ang += double(uxg * nx[i] + uyg * ny[i]);
            atg += double(uxg * tx[i] + uyg * ty[i]);
        }
        Am[i][N] = ang;
        Atg[i]   = float(atg);
    }
    for (int j = 0; j < N; ++j) Am[N][j] = double(Atq[0][j] + Atq[N - 1][j]);
    Am[N][N] = double(Atg[0] + Atg[N - 1]);

    // In-place LU decomposition of (N+1)x(N+1)
    int piv[N + 1];
    for (int i = 0; i <= N; ++i) piv[i] = i;
    for (int k = 0; k <= N; ++k) {
        int maxR = k;
        double maxV = std::fabs(Am[k][k]);
        for (int i = k + 1; i <= N; ++i) {
            double v = std::fabs(Am[i][k]);
            if (v > maxV) { maxV = v; maxR = i; }
        }
        if (maxR != k) {
            std::swap(piv[k], piv[maxR]);
            for (int j = 0; j <= N; ++j) std::swap(Am[k][j], Am[maxR][j]);
        }
        double invDiag = 1.0 / Am[k][k];
        for (int i = k + 1; i <= N; ++i) {
            Am[i][k] *= invDiag;
            double f = Am[i][k];
            for (int j = k + 1; j <= N; ++j) Am[i][j] -= f * Am[k][j];
        }
    }

    for (int idx = 0; idx < 161; ++idx) {
        float adeg = -20.0f + 0.5f * float(idx);
        float a = adeg * kDegToRad;
        float vx = U * std::cos(a), vy = U * std::sin(a);
        double rhs[N + 1], sol[N + 1];
        for (int i = 0; i < N; ++i) rhs[i] = -double(vx * nx[i] + vy * ny[i]);
        rhs[N] = -double(vx * (tx[0] + tx[N - 1]) + vy * (ty[0] + ty[N - 1]));

        for (int i = 0; i <= N; ++i) {
            double s = rhs[piv[i]];
            for (int j = 0; j < i; ++j) s -= Am[i][j] * sol[j];
            sol[i] = s;
        }
        for (int i = N; i >= 0; --i) {
            double s = sol[i];
            for (int j = i + 1; j <= N; ++j) s -= Am[i][j] * sol[j];
            sol[i] = s / Am[i][i];
        }

        float Vt[N];
        for (int i = 0; i < N; ++i) {
            float vt = vx * tx[i] + vy * ty[i] + Atg[i] * float(sol[N]);
            for (int j = 0; j < N; ++j) vt += Atq[i][j] * float(sol[j]);
            Vt[i] = vt;
        }

        float umax = -1e9f, lmax = -1e9f;
        int iu = 0;
        for (int i = 0; i < Nh; ++i) {
            float vu = Vt[Nh + i] / U;
            if (vu > umax) { umax = vu; iu = i; }
            float vl = -Vt[i] / U;
            if (vl > lmax) lmax = vl;
        }
        float feat[8] = {
            -float(sol[N]) * perim / (U * c),
            std::sin(a), std::cos(a),
            umax, umax - (Vt[N - 2] / U),
            xcm[Nh + iu] / c, lmax,
            std::log10(std::max(U * c / nu, 1e4f) / 3.5e6f)
        };
        FViscousSurrogateOutput nnOut = EvalViscousSurrogate(feat);

        float Fx = 0.0f, Fy = 0.0f;
        for (int i = 0; i < N; ++i) {
            float cp = 1.0f - (Vt[i] / U) * (Vt[i] / U);
            Fx += -cp * nx[i] * L[i];
            Fy += -cp * ny[i] * L[i];
        }
        float clPot = (-Fx * std::sin(a) + Fy * std::cos(a)) / c;
        float sa = std::sin(a), ca = std::cos(a);
        float d16 = (std::fabs(a) - 16.0f * kDegToRad) / (9.0f * kDegToRad);
        float clSep = 1.98f * sa * ca + FastSign(sa) * 0.38f * std::exp(-d16 * d16) * (std::fabs(a) > 10.0f * kDegToRad ? 1.0f : 0.0f);

        OutAlphaDeg[idx] = adeg;
        OutClPot[idx]    = clPot;
        OutClSep[idx]    = clSep;
        OutXi[idx]       = nnOut.StallBlend;
        OutFSep[idx]     = nnOut.SeparationPoint;
        OutCd[idx]       = nnOut.DragCoeff;
        OutCm[idx]       = nnOut.PitchMoment;
        OutClStatic[idx] = (1.0f - nnOut.StallBlend) * clPot + nnOut.StallBlend * clSep;
    }
}

} // anonymous namespace

FAeroSolver::FAeroSolver(const FAircraftConfig& Config) : Cfg(Config) {
    DihedRad = Cfg.DihedralDeg * kDegToRad;
    PrecomputeSectionPolarFromAI();
    PrecomputeWingVLM();
}

void FAeroSolver::PrecomputeSectionPolarFromAI() noexcept {
    BuildNaca2412HessSmithPolar(38.0f, PolarAlphaDeg, PolarClPot, PolarClSep,
                                PolarXi, PolarFSep, PolarCd, PolarCm, PolarClStatic);
}

void FAeroSolver::PrecomputeWingVLM() noexcept {
    auto chordf = [&](float y) -> float {
        float ay = std::fabs(y);
        float t = std::max(0.0f, (ay - Cfg.BreakY) / (0.5f * Cfg.WingSpan - Cfg.BreakY));
        return Cfg.RootChord - (Cfg.RootChord - Cfg.TipChord) * t;
    };
    auto twistf = [&](float y) -> float {
        return Cfg.RootTwistDeg + (Cfg.TipTwistDeg - Cfg.RootTwistDeg) * (std::fabs(y) / (0.5f * Cfg.WingSpan));
    };
    auto pt = [&](float xi, float y) -> Vec3 {
        float c = chordf(y);
        float xle = 0.25f * (Cfg.RootChord - c);
        return {xle + xi * c, y, std::fabs(y) * std::tan(DihedRad)};
    };
    auto dycdx = [](float xi) -> float {
        return (xi < 0.4f) ? (0.04f / 0.16f) * (0.4f - xi) : (0.04f / 0.36f) * (0.4f - xi);
    };

    float yn[kWingStrips + 1];
    for (int i = 0; i <= kWingStrips; ++i) {
        yn[i] = -0.5f * Cfg.WingSpan * std::cos(kPi * float(i) / float(kWingStrips));
        TENode[i] = pt(1.0f + 0.25f / float(kWingChord), yn[i]);
    }

    WingArea = 0.0f;
    for (int j = 0; j < kWingStrips; ++j) {
        float yL = yn[j], yR = yn[j + 1], y0 = 0.5f * (yL + yR);
        ChordM[j] = chordf(y0);
        TwistM[j] = twistf(y0);
        YM[j] = y0;
        TEL[j] = pt(1.0f + 0.25f / float(kWingChord), yL);
        TER[j] = pt(1.0f + 0.25f / float(kWingChord), yR);
        QC[j]  = pt(0.25f, y0);
        DS[j]  = (pt(0.25f, yR) - pt(0.25f, yL)).Length();
        WingArea += ChordM[j] * DS[j];

        float frac = std::fabs(y0) / (0.5f * Cfg.WingSpan);
        AilStrip[j]  = (frac >= 0.52f && frac <= 0.95f) ? int(FastSign(y0)) : 0;
        FlapStrip[j] = (frac >= 0.10f && frac <  0.52f);

        for (int k = 0; k < kWingChord; ++k) {
            int r = j * kWingChord + k;
            float xa = (float(k) + 0.25f) / float(kWingChord);
            float xb = (float(k) + 1.25f) / float(kWingChord);
            float xc = (float(k) + 0.75f) / float(kWingChord);
            RA[r] = pt(xa, yL); RB[r] = pt(xa, yR); RC[r] = pt(xb, yR); RD[r] = pt(xb, yL);
            PC[r] = pt(xc, y0);
            StripOfRing[r] = j;
            DycCol[r]   = dycdx(xc);
            TwistCol[r] = TwistM[j];
            AilCol[r]   = (xc > 0.70f) ? AilStrip[j] : 0;
            FlapCol[r]  = (xc > 0.70f) && FlapStrip[j];
        }
    }
    WingAR  = (Cfg.WingSpan * Cfg.WingSpan) / WingArea;
    WingMAC = WingArea / Cfg.WingSpan;

    // Precompute static 48x48 bound vortex ring unit influence matrices
    constexpr float rc = 0.01f;
    for (int i = 0; i < kWingRings; ++i) {
        for (int j = 0; j < kWingRings; ++j) {
            Vec3 v = BiotSavartSegmentUnit(PC[i], RA[j], RB[j], rc)
                   + BiotSavartSegmentUnit(PC[i], RB[j], RC[j], rc)
                   + BiotSavartSegmentUnit(PC[i], RC[j], RD[j], rc)
                   + BiotSavartSegmentUnit(PC[i], RD[j], RA[j], rc);
            Wx[i][j] = v.x; Wy[i][j] = v.y; Wz[i][j] = v.z;
        }
    }

    // Horizontal & Vertical Tail geometry
    HTailArea = Cfg.HTailSpan * Cfg.HTailChord;
    HTailAR   = (Cfg.HTailSpan * Cfg.HTailSpan) / HTailArea;
    VTailArea = Cfg.VTailHeight * Cfg.VTailChord;
    VTailAR   = 1.55f * (Cfg.VTailHeight * Cfg.VTailHeight) / VTailArea;

    float dyh = Cfg.HTailSpan / float(kHTailStrips);
    for (int j = 0; j < kHTailStrips; ++j) {
        float ym = -0.5f * Cfg.HTailSpan + (float(j) + 0.5f) * dyh;
        HTailDS[j]   = dyh * Cfg.HTailChord;
        HTailPosB[j] = {-Cfg.HTailArmX, ym, Cfg.HTailPosZ};
        HTailPosW[j] = {Cfg.WingCGOffset.x + Cfg.HTailArmX, ym, Cfg.WingCGOffset.z - Cfg.HTailPosZ};
    }
}

Vec3 FAeroSolver::BiotSavartSegmentUnit(const Vec3& Q, const Vec3& SA, const Vec3& SB, float Rc) noexcept {
    Vec3 r1 = Q - SA;
    Vec3 r2 = Q - SB;
    Vec3 r0 = SB - SA;
    Vec3 c  = r1.Cross(r2);
    float c2 = c.LengthSq();
    float n1 = std::max(r1.Length(), 1e-9f);
    float n2 = std::max(r2.Length(), 1e-9f);
    float d  = r0.Dot(r1 * (1.0f / n1) - r2 * (1.0f / n2));
    float kf = d / (4.0f * kPi * (c2 + Rc * Rc * r0.LengthSq() + 1e-14f));
    return c * kf;
}

void FAeroSolver::QuerySection(float AlphaRad, float& ClPot, float& ClSep, float& Xi, float& FSep, float& Cd, float& Cm) const noexcept {
    float ad = Clamp(AlphaRad * kRadToDeg, -20.0f, 60.0f);
    float fidx = (ad + 20.0f) * 2.0f;
    int i0 = ClampInt(int(fidx), 0, kPolarPts - 2);
    float t = fidx - float(i0);
    auto lerp = [t](float a, float b) { return a + t * (b - a); };
    ClPot = lerp(PolarClPot[i0], PolarClPot[i0 + 1]);
    ClSep = lerp(PolarClSep[i0], PolarClSep[i0 + 1]);
    Xi    = lerp(PolarXi[i0],    PolarXi[i0 + 1]);
    FSep  = lerp(PolarFSep[i0],  PolarFSep[i0 + 1]);
    Cd    = lerp(PolarCd[i0],    PolarCd[i0 + 1]);
    Cm    = lerp(PolarCm[i0],    PolarCm[i0 + 1]);
}

void FAeroSolver::ComputeWingNormals(float dL, float dR, float FlapDeg, float ElasticTipTwistDeg, Vec3 OutN0[kWingRings]) const noexcept {
    float cg = std::cos(DihedRad), sg_val = std::sin(DihedRad);
    float halfSpan = 0.5f * Cfg.WingSpan;
    for (int i = 0; i < kWingRings; ++i) {
        float d = 0.0f;
        if (AilCol[i] == -1) d = dL;
        else if (AilCol[i] == 1) d = dR;
        if (FlapCol[i]) d = FlapDeg;
        // Aeroelastic torsion twist varies quadratically from 0 at root to ElasticTipTwistDeg at tips
        float yFrac = std::fabs(PC[i].y) / halfSpan;
        float elasticTw = ElasticTipTwistDeg * (yFrac * yFrac);
        float s = DycCol[i] - std::tan((TwistCol[i] + elasticTw) * kDegToRad) - std::tan(d * kDegToRad);
        float invLen = 1.0f / std::sqrt(1.0f + s * s);
        float nlx = -s * invLen, nlz = invLen;
        float sg = FastSign(PC[i].y);
        OutN0[i] = {nlx, -sg * sg_val * nlz, cg * nlz};
    }
}

void FAeroSolver::BuildAIC(const Vec3 N0[kWingRings], const Vec3& Ew, float Lw, float OutAIC[kWingRings][kWingRings],
                           Vec3 OutAttA[kWingStrips], Vec3 OutAttB[kWingStrips], Vec3 OutAttC[kWingStrips], Vec3 OutAttD[kWingStrips]) const noexcept
{
    for (int s = 0; s < kWingStrips; ++s) {
        OutAttA[s] = TEL[s];
        OutAttB[s] = TER[s];
        OutAttC[s] = TER[s] + Ew * Lw;
        OutAttD[s] = TEL[s] + Ew * Lw;
    }
    constexpr float rc = 0.01f;
    for (int i = 0; i < kWingRings; ++i) {
        const Vec3& ni = N0[i];
        for (int j = 0; j < kWingRings; ++j) {
            OutAIC[i][j] = Wx[i][j] * ni.x + Wy[i][j] * ni.y + Wz[i][j] * ni.z;
        }
        for (int s = 0; s < kWingStrips; ++s) {
            int teRing = s * kWingChord + (kWingChord - 1);
            Vec3 v = BiotSavartSegmentUnit(PC[i], OutAttA[s], OutAttB[s], rc)
                   + BiotSavartSegmentUnit(PC[i], OutAttB[s], OutAttC[s], rc)
                   + BiotSavartSegmentUnit(PC[i], OutAttC[s], OutAttD[s], rc)
                   + BiotSavartSegmentUnit(PC[i], OutAttD[s], OutAttA[s], rc);
            OutAIC[i][teRing] += v.Dot(ni);
        }
    }
}

void FAeroSolver::SolveLU48(float A[kWingRings][kWingRings], int Pivot[kWingRings]) const noexcept {
    for (int i = 0; i < kWingRings; ++i) Pivot[i] = i;
    for (int k = 0; k < kWingRings; ++k) {
        int maxR = k;
        float maxV = std::fabs(A[k][k]);
        for (int i = k + 1; i < kWingRings; ++i) {
            float v = std::fabs(A[i][k]);
            if (v > maxV) { maxV = v; maxR = i; }
        }
        if (maxR != k) {
            std::swap(Pivot[k], Pivot[maxR]);
            for (int j = 0; j < kWingRings; ++j) std::swap(A[k][j], A[maxR][j]);
        }
        float invDiag = 1.0f / (std::fabs(A[k][k]) > 1e-12f ? A[k][k] : 1e-12f);
        for (int i = k + 1; i < kWingRings; ++i) {
            A[i][k] *= invDiag;
            float f = A[i][k];
            for (int j = k + 1; j < kWingRings; ++j) A[i][j] -= f * A[k][j];
        }
    }
}

void FAeroSolver::BackSubLU48(const float LU[kWingRings][kWingRings], const int Pivot[kWingRings],
                              const float Rhs[kWingRings], float Sol[kWingRings]) const noexcept {
    for (int i = 0; i < kWingRings; ++i) {
        float s = Rhs[Pivot[i]];
        for (int j = 0; j < i; ++j) s -= LU[i][j] * Sol[j];
        Sol[i] = s;
    }
    for (int i = kWingRings - 1; i >= 0; --i) {
        float s = Sol[i];
        for (int j = i + 1; j < kWingRings; ++j) s -= LU[i][j] * Sol[j];
        Sol[i] = s / LU[i][i];
    }
}

void FAeroSolver::SymTailPolar(float AlphaRad, float AR, float& OutCl, float& OutCd) noexcept {
    float a0 = (2.0f * kPi) / (1.0f + 2.0f / std::max(AR, 1.5f));
    float blend = 1.0f / (1.0f + std::exp((std::fabs(AlphaRad) - 15.5f * kDegToRad) / (2.5f * kDegToRad)));
    float sa = std::sin(AlphaRad), ca = std::cos(AlphaRad);
    OutCl = blend * (a0 * sa * ca) + (1.0f - blend) * (1.65f * sa * ca);
    OutCd = 0.009f + (OutCl * OutCl) / (kPi * 0.85f * AR) + (1.0f - blend) * 1.65f * sa * sa;
}

void FAeroSolver::CoalesceFarSplats3D(const Vec3& AircraftPosE, float MergeDistSq) noexcept {
    // Moment-conserving pairwise merging of far-field splats with aligned vorticity.
    // Keeps active splat count bounded (~90-140) without breaking Kelvin's theorem!
    bool used[kMaxSplats] = {};
    bool removeMask[kMaxSplats] = {};

    for (int i = 0; i < NumSplats; ++i) {
        if (used[i]) continue;
        float dist2 = (Splats[i].PosEarth - AircraftPosE).LengthSq();
        if (dist2 < MergeDistSq) continue;

        float mergeRad = 1.4f + 0.08f * std::sqrt(dist2);
        float bestD2 = mergeRad * mergeRad;
        int bestJ = -1;
        for (int j = i + 1; j < NumSplats; ++j) {
            if (used[j]) continue;
            if (Splats[i].AlphaEarth.Dot(Splats[j].AlphaEarth) <= 0.0f) continue;
            float d2 = (Splats[i].PosEarth - Splats[j].PosEarth).LengthSq();
            if (d2 < bestD2) {
                bestD2 = d2;
                bestJ = j;
            }
        }
        if (bestJ >= 0) {
            FVortexSplat3D& A = Splats[i];
            const FVortexSplat3D& B = Splats[bestJ];
            float wa = A.AlphaEarth.Length();
            float wb = B.AlphaEarth.Length();
            float w1 = wa / (wa + wb + 1e-12f);
            float w2 = 1.0f - w1;
            Vec3 mu = A.PosEarth * w1 + B.PosEarth * w2;
            float d1sq = (A.PosEarth - mu).LengthSq();
            float d2sq = (B.PosEarth - mu).LengthSq();
            float sig2 = w1 * (A.Sigma * A.Sigma + d1sq / 3.0f) + w2 * (B.Sigma * B.Sigma + d2sq / 3.0f);

            A.PosEarth   = mu;
            A.AlphaEarth = A.AlphaEarth + B.AlphaEarth;
            A.Sigma      = std::min(std::sqrt(sig2), 2.5f);
            A.Age        = w1 * A.Age + w2 * B.Age;
            used[i] = true;
            used[bestJ] = true;
            removeMask[bestJ] = true;
        }
    }

    int writeIdx = 0;
    for (int i = 0; i < NumSplats; ++i) {
        if (!removeMask[i]) {
            if (writeIdx != i) Splats[writeIdx] = Splats[i];
            ++writeIdx;
        }
    }
    NumSplats = writeIdx;
}

FAeroTelemetry FAeroSolver::EvaluateAeroOnly(
    FAircraftState& State,
    const FAircraftControls& Controls,
    const FEnvironmentWind& Wind,
    float Dt,
    bool bEnableVortexSplats,
    const FAtmosphereField* Atmos,
    float SimTimeSec) noexcept
{
    const float altMSL = std::max(0.0f, -State.PosEarthNED.z);
    const float groundH = Atmos ? Atmos->SampleTerrainHeightMSL(State.PosEarthNED.x, State.PosEarthNED.y) : Wind.GroundAltitudeMSL;
    const float altAGL = std::max(0.5f, altMSL - groundH);

    // Real Weather Density Altitude: Ideal Gas Law P / (R * T) with QNH & ISA temp deviation!
    const float tempK = std::max(216.65f, (288.15f + Wind.TempOffsetISAC) - 0.0065f * altMSL);
    const float pressPa = (Wind.SeaLevelPressureHPa * 100.0f)
                        * std::pow(std::max(0.15f, 1.0f - 2.25577e-5f * altMSL), 5.25588f);
    const float rho = pressPa / (287.058f * tempK);
    const float ice = Clamp(State.IceAccretion, 0.0f, 1.0f);

    const Mat3 R_EB = State.Orientation.ToDCM(); // Body -> Earth
    const Vec3 windCG_E = Atmos ? Atmos->SampleWindNED(State.PosEarthNED, SimTimeSec) : Wind.WindEarthNED;
    const Vec3 windB = R_EB.MulTranspose(windCG_E);
    const Vec3 velRelB = State.VelBody - windB;
    const float Vmag = std::max(velRelB.Length(), 2.0f);

    // Per-strip local atmospheric wind perturbation in Body frame (for real roll/pitch from thermals & rotors!)
    Vec3 stripWindDeltaB[kWingStrips];
    if (Atmos) {
        for (int j = 0; j < kWingStrips; ++j) {
            Vec3 rjB = {-(QC[j].x - Cfg.WingCGOffset.x), QC[j].y, -(QC[j].z - Cfg.WingCGOffset.z)};
            Vec3 pE  = State.PosEarthNED + R_EB.Mul(rjB);
            Vec3 wE  = Atmos->SampleWindNED(pE, SimTimeSec);
            stripWindDeltaB[j] = R_EB.MulTranspose(wE - windCG_E);
        }
    } else {
        for (int j = 0; j < kWingStrips; ++j) stripWindDeltaB[j] = {0.0f, 0.0f, 0.0f};
    }

    // 1. 3D Azimuthal Blade-Element Propeller (Thrust, Windmilling, P-Factor, Gyro Precession, Helical Slipstream!)
    FPropellerResult PropRes = FBladeElementPropeller::EvaluateAndStep(
        Cfg.Prop, velRelB, State.OmegaBody, rho, Controls.Throttle, State.PropOmegaRad, Dt);
    const Vec3 Fprop = PropRes.ForceBody;
    const Vec3 Mprop = PropRes.MomentBody;
    const float dVprop = PropRes.AxialSlipMps;
    const float wSwirlOmega = PropRes.SwirlOmegaRadS; // Helical slipstream angular rate (+CW about +x)

    // Helper: exact 3D helical slipstream airflow perturbation in Body frame at position rB:
    //   v_slip_B = { -axial_boost, -w_swirl * (z - z_hub), +w_swirl * (y - y_hub) }
    auto evalSlipstreamAirB = [&](const Vec3& rB, float axialDecay, float swirlDecay) -> Vec3 {
        float dy = rB.y - Cfg.Prop.HubPosBody.y;
        float dz = rB.z - Cfg.Prop.HubPosBody.z;
        float rad = std::hypot(dy, dz);
        float Rtube = Cfg.Prop.RadiusM * 1.08f;
        if (rad >= Rtube) return {0.0f, 0.0f, 0.0f};
        float env = 1.0f - (rad / Rtube) * (rad / Rtube) * 0.35f; // Smooth radial profile
        return {
            -axialDecay * dVprop * env,
            -swirlDecay * wSwirlOmega * dz * env,
             swirlDecay * wSwirlOmega * dy * env
        };
    };

    // 2. Transform active Earth-frame 3D Vortex Splats (+ Mirror-Image Ground Splats when AGL < b!)
    Vec3 pw[kMaxSplats], aw[kMaxSplats];
    float sw2[kMaxSplats];
    Vec3 pwImg[kMaxSplats], awImg[kMaxSplats];
    const bool bUseMirrorGround = (bEnableVortexSplats && altAGL < Cfg.WingSpan);
    const float zGroundNED = -groundH;
    int nSp = (bEnableVortexSplats) ? NumSplats : 0;
    for (int k = 0; k < nSp; ++k) {
        Vec3 pB = R_EB.MulTranspose(Splats[k].PosEarth - State.PosEarthNED);
        Vec3 aB = R_EB.MulTranspose(Splats[k].AlphaEarth);
        pw[k]  = {-pB.x + Cfg.WingCGOffset.x, pB.y, -pB.z + Cfg.WingCGOffset.z};
        aw[k]  = {-aB.x, aB.y, -aB.z};
        sw2[k] = Splats[k].Sigma * Splats[k].Sigma;

        if (bUseMirrorGround) {
            // Exact hydrodynamic reflection across horizontal plane z = zGroundNED:
            //   Pos_img = (x, y, 2*zGround - z),  Alpha_img = (-ax, -ay, +az) -> induces real UPWASH!
            Vec3 pImgE = {Splats[k].PosEarth.x, Splats[k].PosEarth.y, 2.0f * zGroundNED - Splats[k].PosEarth.z};
            Vec3 aImgE = {-Splats[k].AlphaEarth.x, -Splats[k].AlphaEarth.y, Splats[k].AlphaEarth.z};
            Vec3 pImgB = R_EB.MulTranspose(pImgE - State.PosEarthNED);
            Vec3 aImgB = R_EB.MulTranspose(aImgE);
            pwImg[k] = {-pImgB.x + Cfg.WingCGOffset.x, pImgB.y, -pImgB.z + Cfg.WingCGOffset.z};
            awImg[k] = {-aImgB.x, aImgB.y, -aImgB.z};
        }
    }

    auto evalSplatsW = [&](const Vec3& q) -> Vec3 {
        Vec3 u = {0.0f, 0.0f, 0.0f};
        for (int k = 0; k < nSp; ++k) {
            Vec3 r = q - pw[k];
            u += r.Cross(aw[k]) * WinckelmansFactor(r.LengthSq(), sw2[k]);
            if (bUseMirrorGround) {
                Vec3 rI = q - pwImg[k];
                u += rI.Cross(awImg[k]) * WinckelmansFactor(rI.LengthSq(), sw2[k]);
            }
        }
        return u;
    };

    // 3. Main Wing: 3D VLM + AI Decambering + High-Wing Crossflow
    Vec3 VinfW = {velRelB.x, -velRelB.y, velRelB.z};
    float Uw = std::max(VinfW.Length(), 2.0f);
    Vec3 ew = VinfW * (1.0f / Uw);
    float betaB = std::asin(Clamp(velRelB.y / Vmag, -1.0f, 1.0f));

    Vec3 N0[kWingRings];
    ComputeWingNormals(Controls.AileronDeg, -Controls.AileronDeg, Controls.FlapDeg, State.WingTipTwistDeg, N0);

    float AIC[kWingRings][kWingRings];
    Vec3 attA[kWingStrips], attB[kWingStrips], attC[kWingStrips], attD[kWingStrips];
    // Keep attached VLM wake long enough to satisfy the Kutta condition & match 3D lift slope
    // regardless of tick rate (120 Hz dt = 0.0083s would otherwise truncate wake to 0.4 m!).
    float Lw = 60.0f;
    float LwShed = (bEnableVortexSplats && Dt > 0.0f) ? std::max(Uw * Dt, 0.4f) : 60.0f;
    BuildAIC(N0, ew, Lw, AIC, attA, attB, attC, attD);

    int pivot[kWingRings];
    SolveLU48(AIC, pivot);

    float baseRhs[kWingRings];
    for (int i = 0; i < kWingRings; ++i) {
        Vec3 rColB = {-(PC[i].x - Cfg.WingCGOffset.x), PC[i].y, -(PC[i].z - Cfg.WingCGOffset.z)};
        Vec3 vRotB = State.OmegaBody.Cross(rColB) - stripWindDeltaB[StripOfRing[i]];
        Vec3 vColW = VinfW + Vec3{vRotB.x, -vRotB.y, vRotB.z};

        float yNorm = PC[i].y / (0.5f * Cfg.WingSpan);
        // High-wing fuselage-junction crossflow -> brings Cl_beta into real C172 range (-0.08 .. -0.12 /rad)
        vColW.z += 0.165f * Vmag * std::sin(betaB) * FastSign(yNorm) * std::exp(-1.8f * std::fabs(yNorm));
        // Exact 3D helical propwash (axial + asymmetric vertical swirl on left/right wing roots!)
        Vec3 slipB = evalSlipstreamAirB(rColB, 0.85f, 0.55f);
        // Convert airflow vector in Body frame (-x aft, +y right, +z down) to Wing frame (+x aft, +y right, +z up)
        vColW += Vec3{-slipB.x, slipB.y, -slipB.z};
        if (nSp > 0) vColW += evalSplatsW(PC[i]);
        baseRhs[i] = -vColW.Dot(N0[i]);
    }

    // Ground effect factor
    float geFac = 1.0f;
    if (altAGL < Cfg.WingSpan) {
        float hb = std::max(altAGL / Cfg.WingSpan, 0.08f);
        float t = 16.0f * hb;
        geFac = (t * t) / (1.0f + t * t);
    }

    // Decambering iteration using precomputed AI section polar
    float G[kWingRings], rhs[kWingRings];
    float aeff[kWingStrips], cl[kWingStrips];
    const float dclFlapVal = (Controls.FlapDeg > 0.0f) ? 0.55f * (Controls.FlapDeg / 30.0f) : 0.0f;
    const float daL0FlapVal = (Controls.FlapDeg > 0.0f) ? -TauFlap * Controls.FlapDeg * kDegToRad : 0.0f;

    for (int it = 0; it < 35; ++it) {
        for (int i = 0; i < kWingRings; ++i) {
            rhs[i] = baseRhs[i] - Uw * State.Dal[StripOfRing[i]] * N0[i].z;
        }
        BackSubLU48(AIC, pivot, rhs, G);

        float maxRes = 0.0f;
        float dalNext[kWingStrips];
        for (int j = 0; j < kWingStrips; ++j) {
            int teRing = j * kWingChord + (kWingChord - 1);
            float clp = 2.0f * G[teRing] / (Uw * ChordM[j]);
            float daL0 = FlapStrip[j] ? daL0FlapVal : 0.0f;
            aeff[j] = clp / (2.0f * kPi) + (AlphaL0 + daL0) - State.Dal[j];

            float clPot, clSep, xiSt, fSt, cdDum, cmDum;
            // Leading-edge icing shifts effective stall onset earlier by up to +4.5 deg & reduces attached lift!
            float aQuery = aeff[j] + ice * (4.5f * kDegToRad);
            QuerySection(aQuery, clPot, clSep, xiSt, fSt, cdDum, cmDum);
            clPot *= (1.0f - 0.18f * ice);
            float dclF = FlapStrip[j] ? dclFlapVal * (1.0f - 0.30f * ice) : 0.0f;
            float clt;
            if (Dt > 0.0f) {
                float xi = State.XiLag[j];
                clt = (1.0f - xi) * clPot + xi * clSep + dclF * (1.0f - xi);
            } else {
                clt = (1.0f - xiSt) * clPot + xiSt * clSep + dclF * (fSt > 0.15f ? 1.0f : 0.0f);
            }
            cl[j] = clt;
            float res = clt - clp;
            maxRes = std::max(maxRes, std::fabs(res));
            dalNext[j] = State.Dal[j] + 0.35f * res / (2.0f * kPi);
        }
        for (int j = 0; j < kWingStrips; ++j) {
            float lap = (j > 0 && j < kWingStrips - 1) ? (dalNext[j - 1] - 2.0f * dalNext[j] + dalNext[j + 1]) : 0.0f;
            State.Dal[j] = Clamp(dalNext[j] + 0.12f * lap, -0.7f, 0.35f);
        }
        if (maxRes < 4e-4f) break;
    }

    // Update dynamic stall lag
    float minSep = 1.0f;
    for (int j = 0; j < kWingStrips; ++j) {
        float clPot, clSep, xiSt, fSt, cdDum, cmDum;
        QuerySection(aeff[j] + ice * (4.5f * kDegToRad), clPot, clSep, xiSt, fSt, cdDum, cmDum);
        if (Dt > 0.0f) {
            float tau = 2.6f * ChordM[j] / Uw;
            State.XiLag[j] += (xiSt - State.XiLag[j]) * (Dt / (tau * (1.0f + (xiSt < State.XiLag[j] ? 0.6f : 0.0f))));
            State.FLag[j]  += (fSt  - State.FLag[j])  * (Dt / (tau * (1.0f + (fSt  > State.FLag[j]  ? 0.6f : 0.0f))));
        } else {
            State.XiLag[j] = xiSt;
            State.FLag[j]  = fSt;
        }
        minSep = std::min(minSep, State.FLag[j]);
    }

    // Wing Forces & Moments in Body Frame
    Vec3 FwingB = {}, MwingB = {};
    float cgD = std::cos(DihedRad), sgD = std::sin(DihedRad);
    for (int j = 0; j < kWingStrips; ++j) {
        Vec3 rjB = {-(QC[j].x - Cfg.WingCGOffset.x), QC[j].y, -(QC[j].z - Cfg.WingCGOffset.z)};
        Vec3 vAirB = -(velRelB + State.OmegaBody.Cross(rjB)) + stripWindDeltaB[j]
                   + evalSlipstreamAirB(rjB, 0.85f, 0.55f);
        float uLoc = std::max(std::hypot(vAirB.x, vAirB.z), 1.0f);
        float qLoc = 0.5f * rho * uLoc * uLoc;

        float dStrip = 0.0f;
        if (AilStrip[j] == -1) dStrip = Controls.AileronDeg;
        else if (AilStrip[j] == 1) dStrip = -Controls.AileronDeg;
        if (FlapStrip[j]) dStrip = Controls.FlapDeg;

        float aLoc = std::atan2(-vAirB.z, std::max(-vAirB.x, 0.5f))
                   + TwistM[j] * kDegToRad + TauFlap * dStrip * kDegToRad;
        float ai = (aLoc - aeff[j]) * geFac;

        float d1, d2, d3, d4, cdj, cmj;
        QuerySection(aeff[j] + ice * (4.5f * kDegToRad), d1, d2, d3, d4, cdj, cmj);
        cdj += 0.035f * ice; // Leading-edge ice roughness drag penalty
        if (FlapStrip[j] && Controls.FlapDeg > 0.0f) {
            float fr = Controls.FlapDeg / 30.0f;
            cdj += 0.045f * fr * std::sqrt(fr);
            cmj -= 0.14f * fr;
        }
        float dS = ChordM[j] * DS[j];
        Vec3 eDragB = vAirB.Normalized();
        Vec3 eSpanB = {0.0f, cgD, -FastSign(YM[j]) * sgD};
        Vec3 eLiftB = eDragB.Cross(eSpanB).Normalized();

        // Unsteady 3D Added Mass / Apparent Mass term: rho * (dGamma/dt) * dS
        float fUnsteady = 0.0f;
        if (Dt > 0.0f) {
            int teRing = j * kWingChord + (kWingChord - 1);
            float gCurr = G[teRing];
            float dGdt = Clamp((gCurr - State.PrevGammaTE[j]) / Dt, -250.0f, 250.0f);
            State.PrevGammaTE[j] = gCurr;
            fUnsteady = 0.30f * rho * dGdt * dS;
        }

        Vec3 Fj = (eLiftB * ((cl[j] * std::cos(ai) - cdj * std::sin(ai)) * qLoc * dS + fUnsteady)
                 + eDragB * ((cl[j] * std::sin(ai) + cdj * std::cos(ai)) * qLoc * dS));
        Vec3 Mj = rjB.Cross(Fj) + eSpanB * (qLoc * dS * ChordM[j] * cmj);
        FwingB += Fj;
        MwingB += Mj;
    }

    // Update 1st-mode Wing Aeroelastic Bending & Torsion Twist (smoothly tracks g-load!)
    const float effMassKg = Cfg.MassKg + 35.0f * ice;
    const float loadG = Clamp(-FwingB.z / (effMassKg * 9.80665f), -3.0f, 6.0f);
    const float targetFlexM  = 0.055f * (loadG - 1.0f); // ~16 cm upward tip flex at +4g (strut-braced C172)
    const float targetTwistD = -0.32f * (loadG - 1.0f); // Aeroelastic washout twist (-1.0 deg at +4g)
    if (Dt > 0.0f) {
        float elBlend = std::min(1.0f, Dt * 18.0f);
        State.WingLoadFactorG += (loadG        - State.WingLoadFactorG) * elBlend;
        State.WingTipDeflectM += (targetFlexM  - State.WingTipDeflectM) * elBlend;
        State.WingTipTwistDeg += (targetTwistD - State.WingTipTwistDeg) * elBlend;
    } else {
        State.WingLoadFactorG = loadG;
        State.WingTipDeflectM = targetFlexM;
        State.WingTipTwistDeg = targetTwistD;
    }

    // 4. 7-Station 3D Fuselage + Fixed Gear/Struts + Dynamic Tail Blanking & Stall Buffeting
    const float wingRootAttach = 0.25f * (State.FLag[6] + State.FLag[7] + State.FLag[8] + State.FLag[9]);
    FFuselageResult FuseRes = FFuselageModel::Evaluate(
        velRelB, State.OmegaBody, rho, WingArea, wingRootAttach, SimTimeSec, evalSlipstreamAirB);
    const Vec3 FfuseB = FuseRes.ForceBody;
    const Vec3 MfuseB = FuseRes.MomentBody;

    // 5. Horizontal Tail (Inside Live 3D Wing Downwash + Splat Wake + Propwash + Dynamic Blanking!)
    Vec3 FhtB = {}, MhtB = {};
    for (int j = 0; j < kHTailStrips; ++j) {
        // Wing bound + attached wake + splats induced velocity at H-tail strip
        Vec3 uWingW = {0.0f, 0.0f, 0.0f};
        for (int r = 0; r < kWingRings; ++r) {
            Vec3 v = BiotSavartSegmentUnit(HTailPosW[j], RA[r], RB[r], 0.25f)
                   + BiotSavartSegmentUnit(HTailPosW[j], RB[r], RC[r], 0.25f)
                   + BiotSavartSegmentUnit(HTailPosW[j], RC[r], RD[r], 0.25f)
                   + BiotSavartSegmentUnit(HTailPosW[j], RD[r], RA[r], 0.25f);
            uWingW += v * G[r];
        }
        for (int s = 0; s < kWingStrips; ++s) {
            int teRing = s * kWingChord + (kWingChord - 1);
            Vec3 v = BiotSavartSegmentUnit(HTailPosW[j], attA[s], attB[s], 0.25f)
                   + BiotSavartSegmentUnit(HTailPosW[j], attB[s], attC[s], 0.25f)
                   + BiotSavartSegmentUnit(HTailPosW[j], attC[s], attD[s], 0.25f)
                   + BiotSavartSegmentUnit(HTailPosW[j], attD[s], attA[s], 0.25f);
            uWingW += v * G[teRing];
        }
        if (nSp > 0) uWingW += evalSplatsW(HTailPosW[j]);
        Vec3 uWakeB = {-uWingW.x, uWingW.y, -uWingW.z};

        Vec3 rjB = HTailPosB[j];
        Vec3 vAirB = -(velRelB + State.OmegaBody.Cross(rjB)) + uWakeB
                   + evalSlipstreamAirB(rjB, 0.70f, 0.35f);
        float uLoc = std::max(std::hypot(vAirB.x, vAirB.z), 1.0f);
        float qLoc = FuseRes.HTailEtaFactor * 0.5f * rho * uLoc * uLoc;

        float effElevDeg = Controls.ElevatorDeg + Controls.ElevatorTrimDeg;
        float ah = std::atan2(-vAirB.z, std::max(-vAirB.x, 0.5f))
                 + Cfg.HTailIncDeg * kDegToRad + Cfg.ElevTau * effElevDeg * kDegToRad;
        float clh, cdh;
        SymTailPolar(ah, HTailAR, clh, cdh);

        Vec3 eDragB = vAirB.Normalized();
        Vec3 eLiftB = eDragB.Cross({0.0f, 1.0f, 0.0f}).Normalized();
        Vec3 Fj = (eLiftB * clh + eDragB * cdh) * (qLoc * HTailDS[j]);
        FhtB += Fj;
        MhtB += rjB.Cross(Fj);
    }

    // 6. Vertical Tail (Fin + Rudder + Ground-Adjustable Trim Tab + Helical Prop Slipstream + Flat-Spin Blanking!)
    Vec3 rvB = {-Cfg.VTailArmX, 0.0f, Cfg.VTailPosZ};
    // Aft fuselage diffuses the inner swirl core before it reaches the fin (~0.18x swirl decay at x = -4.55 m)
    Vec3 vAirV = -(velRelB + State.OmegaBody.Cross(rvB)) + evalSlipstreamAirB(rvB, 0.55f, 0.16f);
    float uV = std::max(std::hypot(vAirV.x, vAirV.y), 1.0f);
    float qV = FuseRes.VTailEtaFactor * 0.5f * rho * uV * uV;
    // Fixed ground-adjustable rudder trim tab (+1.9 deg right) standard on real Cessna 172R
    // cancels cruise propwash swirl so hands-off cruise stays straight while full-power climb still pulls left!
    constexpr float kGroundRudderTabDeg = 0.7f;
    // Sign convention: +RudderDeg (right pedal) -> +betaV -> tail pushed LEFT (-y) -> NOSE YAWS RIGHT (+Mz)!
    float effRudderDeg = Controls.RudderDeg + kGroundRudderTabDeg;
    float betaV = std::atan2(-vAirV.y, std::max(-vAirV.x, 0.5f)) + Cfg.RudderTau * effRudderDeg * kDegToRad;
    float cyV, cdV;
    SymTailPolar(betaV, VTailAR, cyV, cdV);
    Vec3 eDragV = vAirV.Normalized();
    Vec3 eSideV = Vec3{0.0f, 0.0f, -1.0f}.Cross(eDragV).Normalized();
    Vec3 FvtB = (eSideV * (-cyV) + eDragV * cdV) * (qV * VTailArea);
    Vec3 MvtB = rvB.Cross(FvtB);

    float qInf = 0.5f * rho * Vmag * Vmag;
    float aoaB = std::atan2(velRelB.z, std::max(std::fabs(velRelB.x), 0.5f));

    Vec3 FB = Fprop + FwingB + FhtB + FvtB + FfuseB;
    Vec3 MB = Mprop + MwingB + MhtB + MvtB + MfuseB;

    // 7. Shed & Advect 3D Vortex Splats in Earth NED Frame
    if (bEnableVortexSplats && Dt > 0.0f) {
        float dG[kWingStrips + 1];
        for (int i = 0; i <= kWingStrips; ++i) {
            float gL = (i > 0) ? G[(i - 1) * kWingChord + (kWingChord - 1)] : 0.0f;
            float gR = (i < kWingStrips) ? G[i * kWingChord + (kWingChord - 1)] : 0.0f;
            dG[i] = gL - gR;
        }
        // Pick top 6 strongest trailing vortices per step (wingtips + stall break)
        int order[kWingStrips + 1];
        for (int i = 0; i <= kWingStrips; ++i) order[i] = i;
        std::partial_sort(order, order + 6, order + kWingStrips + 1,
            [&](int a, int b) { return std::fabs(dG[a]) > std::fabs(dG[b]); });

        for (int p = 0; p < 6 && NumSplats < kMaxSplats; ++p) {
            int idx = order[p];
            Vec3 newPW = TENode[idx] + ew * (0.5f * LwShed);
            Vec3 newAW = ew * (dG[idx] * LwShed);
            Vec3 newPB = {-(newPW.x - Cfg.WingCGOffset.x), newPW.y, -(newPW.z - Cfg.WingCGOffset.z)};
            Vec3 newAB = {-newAW.x, newAW.y, -newAW.z};

            FVortexSplat3D& sp = Splats[NumSplats++];
            sp.PosEarth   = State.PosEarthNED + R_EB.Mul(newPB);
            sp.AlphaEarth = R_EB.Mul(newAB);
            sp.Sigma      = 0.42f;
            sp.Age        = 0.0f;
        }

        // Fast symmetric pairwise wake drift using Winckelmans-Leonard kernel (zero erff/exp!)
        Vec3 drift[kMaxSplats];
        for (int i = 0; i < NumSplats; ++i) {
            drift[i] = Atmos ? Atmos->SampleWindNED(Splats[i].PosEarth, SimTimeSec) : Wind.WindEarthNED;
        }
        for (int i = 0; i < NumSplats; ++i) {
            const Vec3& pi = Splats[i].PosEarth;
            const Vec3& ai = Splats[i].AlphaEarth;
            const float si2 = Splats[i].Sigma * Splats[i].Sigma;
            for (int j = i + 1; j < NumSplats; ++j) {
                Vec3 r = pi - Splats[j].PosEarth;
                float r2 = r.LengthSq();
                float sj2 = Splats[j].Sigma * Splats[j].Sigma;
                float fj = WinckelmansFactor(r2, sj2);
                float fi = WinckelmansFactor(r2, si2);
                drift[i] += r.Cross(Splats[j].AlphaEarth) * fj;
                drift[j] -= r.Cross(ai) * fi; // -r x ai == -(r x ai)
            }
        }

        int writeIdx = 0;
        for (int i = 0; i < NumSplats; ++i) {
            Splats[i].PosEarth += drift[i] * Dt;
            Splats[i].Sigma = std::sqrt(Splats[i].Sigma * Splats[i].Sigma + 2.0f * 0.04f * Dt);
            Splats[i].Age  += Dt;
            if ((Splats[i].PosEarth - State.PosEarthNED).LengthSq() < 65.0f * 65.0f) {
                if (writeIdx != i) Splats[writeIdx] = Splats[i];
                ++writeIdx;
            }
        }
        NumSplats = writeIdx;

        // Moment-conserving far-field coalescence keeps active splats ~90-130 (sub-0.5 ms/step!)
        if (NumSplats > 110) {
            CoalesceFarSplats3D(State.PosEarthNED, 14.0f * 14.0f);
        }
    }

    // Build Telemetry (including IAS vs TAS, Load Factor, Wing Flex, and Control Stick Hinge Forces!)
    FAeroTelemetry Tel;
    Vec3 Faero = FB - Fprop;
    Vec3 eul = State.Orientation.ToEulerZYX();
    // Aerodynamic hinge forces on pilot's yoke (scales with dynamic pressure qInf!)
    const float qHinge = FuseRes.HTailEtaFactor * qInf;
    const float stickPitchN = qHinge * 0.095f * (-(Controls.ElevatorDeg) * kDegToRad + 0.65f * Controls.ElevatorTrimDeg * kDegToRad + 0.25f * aoaB);
    const float stickRollN  = qInf   * 0.065f * (Controls.AileronDeg * kDegToRad);

    Tel.AirspeedMps      = Vmag;
    Tel.IndicatedMps     = Vmag * std::sqrt(rho / 1.225f);
    Tel.AirDensityKgM3   = rho;
    Tel.AltitudeM        = altMSL;
    Tel.AoADeg           = aoaB * kRadToDeg;
    Tel.BetaDeg          = betaB * kRadToDeg;
    Tel.RollDeg          = eul.x * kRadToDeg;
    Tel.PitchDeg         = eul.y * kRadToDeg;
    Tel.YawDeg           = eul.z * kRadToDeg;
    Tel.LoadFactorG      = State.WingLoadFactorG;
    Tel.CL               = (-Faero.z * std::cos(aoaB) + Faero.x * std::sin(aoaB)) / (qInf * WingArea);
    Tel.CD               = (-Faero.x * std::cos(aoaB) - Faero.z * std::sin(aoaB)) / (qInf * WingArea);
    Tel.Cm               = MB.y / (qInf * WingArea * WingMAC);
    Tel.Cl               = MB.x / (qInf * WingArea * Cfg.WingSpan);
    Tel.Cn               = MB.z / (qInf * WingArea * Cfg.WingSpan);
    Tel.MinSepFrac       = minSep;
    Tel.PropRPM          = PropRes.RPM;
    Tel.PropThrustN      = PropRes.ThrustN;
    Tel.BuffetLevel      = FuseRes.BuffetIntensity;
    Tel.StickPitchForceN = stickPitchN;
    Tel.StickRollForceN  = stickRollN;
    Tel.WingTipFlexM     = State.WingTipDeflectM;
    Tel.ActiveSplats     = NumSplats;
    Tel.ForceBody        = FB;
    Tel.MomentBody       = MB;
    return Tel;
}

FAeroTelemetry FAeroSolver::Step(
    FAircraftState& State,
    const FAircraftControls& Controls,
    const FEnvironmentWind& Wind,
    float Dt,
    bool bEnableVortexSplats,
    const FAtmosphereField* Atmos,
    float SimTimeSec) noexcept
{
    FAeroTelemetry Tel = EvaluateAeroOnly(State, Controls, Wind, Dt, bEnableVortexSplats, Atmos, SimTimeSec);

    const float totalMassKg = Cfg.MassKg + 35.0f * Clamp(State.IceAccretion, 0.0f, 1.0f);
    auto rbRHS = [&](const Vec3& v, const Vec3& w, const Quat& q, const Vec3& Ftot, const Vec3& Mtot,
                     Vec3& dv, Vec3& dw, Vec3& dp, Quat& dq) {
        dv = Ftot * (1.0f / totalMassKg) - w.Cross(v);
        Vec3 Iw = {Cfg.Inertia.x * w.x, Cfg.Inertia.y * w.y, Cfg.Inertia.z * w.z};
        Vec3 rhsM = Mtot - w.Cross(Iw);
        dw = {rhsM.x / Cfg.Inertia.x, rhsM.y / Cfg.Inertia.y, rhsM.z / Cfg.Inertia.z};
        dp = q.ToDCM().Mul(v);
        dq = {
            0.5f * (-q.x * w.x - q.y * w.y - q.z * w.z),
            0.5f * ( q.w * w.x + q.y * w.z - q.z * w.y),
            0.5f * ( q.w * w.y - q.x * w.z + q.z * w.x),
            0.5f * ( q.w * w.z + q.x * w.y - q.y * w.x)
        };
    };

    const Vec3 gNED = {0.0f, 0.0f, totalMassKg * 9.80665f};
    Vec3 Fg1 = State.Orientation.ToDCM().MulTranspose(gNED);
    Vec3 dv1, dw1, dp1; Quat dq1;
    rbRHS(State.VelBody, State.OmegaBody, State.Orientation, Tel.ForceBody + Fg1, Tel.MomentBody, dv1, dw1, dp1, dq1);

    Vec3 vm = State.VelBody + dv1 * (0.5f * Dt);
    Vec3 wm = State.OmegaBody + dw1 * (0.5f * Dt);
    Quat qm = {State.Orientation.w + 0.5f * Dt * dq1.w, State.Orientation.x + 0.5f * Dt * dq1.x,
               State.Orientation.y + 0.5f * Dt * dq1.y, State.Orientation.z + 0.5f * Dt * dq1.z};
    qm.Normalize();
    Vec3 Fg2 = qm.ToDCM().MulTranspose(gNED);
    Vec3 dv2, dw2, dp2; Quat dq2;
    rbRHS(vm, wm, qm, Tel.ForceBody + Fg2, Tel.MomentBody, dv2, dw2, dp2, dq2);

    State.VelBody     += dv2 * Dt;
    State.OmegaBody   += dw2 * Dt;
    State.PosEarthNED += dp2 * Dt;
    State.Orientation  = {State.Orientation.w + Dt * dq2.w, State.Orientation.x + Dt * dq2.x,
                          State.Orientation.y + Dt * dq2.y, State.Orientation.z + Dt * dq2.z};
    State.Orientation.Normalize();
    return Tel;
}

} // namespace AeroCore
