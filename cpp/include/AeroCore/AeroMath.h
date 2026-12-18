#pragma once
#include <cmath>
#include <algorithm>

namespace AeroCore {

static constexpr float kPi = 3.14159265358979323846f;
static constexpr float kDegToRad = kPi / 180.0f;
static constexpr float kRadToDeg = 180.0f / kPi;

struct Vec3 {
    float x = 0.0f, y = 0.0f, z = 0.0f;

    constexpr Vec3() = default;
    constexpr Vec3(float x_, float y_, float z_) : x(x_), y(y_), z(z_) {}

    Vec3 operator+(const Vec3& o) const noexcept { return {x + o.x, y + o.y, z + o.z}; }
    Vec3 operator-(const Vec3& o) const noexcept { return {x - o.x, y - o.y, z - o.z}; }
    Vec3 operator-() const noexcept { return {-x, -y, -z}; }
    Vec3 operator*(float s) const noexcept { return {x * s, y * s, z * s}; }
    Vec3 operator/(float s) const noexcept { float inv = 1.0f / s; return {x * inv, y * inv, z * inv}; }
    Vec3& operator+=(const Vec3& o) noexcept { x += o.x; y += o.y; z += o.z; return *this; }
    Vec3& operator-=(const Vec3& o) noexcept { x -= o.x; y -= o.y; z -= o.z; return *this; }

    float Dot(const Vec3& o) const noexcept { return x * o.x + y * o.y + z * o.z; }
    Vec3 Cross(const Vec3& o) const noexcept {
        return {y * o.z - z * o.y, z * o.x - x * o.z, x * o.y - y * o.x};
    }
    float LengthSq() const noexcept { return x * x + y * y + z * z; }
    float Length() const noexcept { return std::sqrt(LengthSq()); }
    Vec3 Normalized(float eps = 1e-6f) const noexcept {
        float l = Length();
        return (l > eps) ? (*this * (1.0f / l)) : Vec3{0.0f, 0.0f, 0.0f};
    }
};

inline Vec3 operator*(float s, const Vec3& v) noexcept { return v * s; }

struct Mat3 {
    float m[3][3] = {{1,0,0}, {0,1,0}, {0,0,1}};

    Vec3 Mul(const Vec3& v) const noexcept {
        return {
            m[0][0] * v.x + m[0][1] * v.y + m[0][2] * v.z,
            m[1][0] * v.x + m[1][1] * v.y + m[1][2] * v.z,
            m[2][0] * v.x + m[2][1] * v.y + m[2][2] * v.z
        };
    }
    Vec3 MulTranspose(const Vec3& v) const noexcept {
        return {
            m[0][0] * v.x + m[1][0] * v.y + m[2][0] * v.z,
            m[0][1] * v.x + m[1][1] * v.y + m[2][1] * v.z,
            m[0][2] * v.x + m[1][2] * v.y + m[2][2] * v.z
        };
    }
};

struct Quat {
    float w = 1.0f, x = 0.0f, y = 0.0f, z = 0.0f;

    static Quat FromEulerZYX(float phi, float theta, float psi) noexcept {
        float c1 = std::cos(psi * 0.5f),   s1 = std::sin(psi * 0.5f);
        float c2 = std::cos(theta * 0.5f), s2 = std::sin(theta * 0.5f);
        float c3 = std::cos(phi * 0.5f),   s3 = std::sin(phi * 0.5f);
        return {
            c1 * c2 * c3 + s1 * s2 * s3,
            c1 * c2 * s3 - s1 * s2 * c3,
            c1 * s2 * c3 + s1 * c2 * s3,
            s1 * c2 * c3 - c1 * s2 * s3
        };
    }

    void Normalize() noexcept {
        float inv = 1.0f / std::max(std::sqrt(w * w + x * x + y * y + z * z), 1e-12f);
        w *= inv; x *= inv; y *= inv; z *= inv;
    }

    Mat3 ToDCM() const noexcept {
        // Body -> Earth NED rotation matrix
        Mat3 R;
        R.m[0][0] = 1.0f - 2.0f * (y * y + z * z);
        R.m[0][1] = 2.0f * (x * y - w * z);
        R.m[0][2] = 2.0f * (x * z + w * y);
        R.m[1][0] = 2.0f * (x * y + w * z);
        R.m[1][1] = 1.0f - 2.0f * (x * x + z * z);
        R.m[1][2] = 2.0f * (y * z - w * x);
        R.m[2][0] = 2.0f * (x * z - w * y);
        R.m[2][1] = 2.0f * (y * z + w * x);
        R.m[2][2] = 1.0f - 2.0f * (x * x + y * y);
        return R;
    }

    Vec3 ToEulerZYX() const noexcept {
        // Returns {phi (roll), theta (pitch), psi (yaw)} in radians
        float phi = std::atan2(2.0f * (w * x + y * z), 1.0f - 2.0f * (x * x + y * y));
        float sinp = std::max(-1.0f, std::min(1.0f, 2.0f * (w * y - z * x)));
        float theta = std::asin(sinp);
        float psi = std::atan2(2.0f * (w * z + x * y), 1.0f - 2.0f * (y * y + z * z));
        return {phi, theta, psi};
    }
};

} // namespace AeroCore
