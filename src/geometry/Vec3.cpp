#include "GeoTrace/geometry/Vec3.h"
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace geotrace::geometry
{
    double Vec3::Length() const
    {
        return std::hypot(x, y, z);
    }

    Vec3 Vec3::Normalize() const
    {
        if (!std::isfinite(x) || !std::isfinite(y) || !std::isfinite(z))
        {
            throw std::invalid_argument("Cannot normalize a vector with non-finite components.");
        }
        const double scale = std::max({std::abs(x), std::abs(y), std::abs(z)});
        if (scale == 0.0)
        {
            throw std::invalid_argument("Cannot normalize a zero-length vector.");
        }
        const double sx = x / scale;
        const double sy = y / scale;
        const double sz = z / scale;
        const double length = std::sqrt(sx * sx + sy * sy + sz * sz);
        return {sx / length, sy / length, sz / length};
    }

    bool Vec3::IsNearlyZero(double epsilon) const
    {
        return Length() <= epsilon;
    }

    Vec3 Cross(const Vec3 &a, const Vec3 &b)
    {
        return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x};
    }

    double Dot(const Vec3 &a, const Vec3 &b)
    {
        return a.x * b.x + a.y * b.y + a.z * b.z;
    }

    Vec3 operator+(const Vec3 &a, const Vec3 &b)
    {
        return {a.x + b.x, a.y + b.y, a.z + b.z};
    }

    Vec3 Vec3::operator-() const
    {
        return {-x, -y, -z};
    }
}