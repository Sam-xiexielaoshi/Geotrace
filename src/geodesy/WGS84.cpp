#include "GeoTrace/geodesy/WGS84.h"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace geotrace::geodesy
{
    geometry::Vec3 GeodeticToECEF(const GeodeticCoordinate &coordinate)
    {
        const double latitude = coordinate.latitude;
        const double longitude = coordinate.longitude;
        const double height = coordinate.heightMeters;

        if (!std::isfinite(latitude) || latitude < -90.0 || latitude > 90.0)
        {
            throw std::invalid_argument("Latitdute must be finite and between -90 and 90 degrees.");
        }
        if (!std::isfinite(longitude))
        {
            throw std::invalid_argument("Longitude must be finite.");
        }
        if (!std::isfinite(height))
        {
            throw std::invalid_argument("Height must be finite.");
        }

        constexpr double pi = 3.14159265358979323846;
        const double latitudeRadians = latitude * pi / 180.0;
        const double longitudeRadians = longitude * pi / 180.0;

        const double sinLat = std::sin(latitudeRadians);
        const double cosLat = std::cos(latitudeRadians);
        const double sinLon = std::sin(longitudeRadians);
        const double cosLon = std::cos(longitudeRadians);
        const double eccentricitySquared = kWGS84FirstEccentricitySquared;
        const double primeVerticalRadius = kWGS84SemiMajorAxis / std::sqrt(1.0 - eccentricitySquared * sinLat * sinLat);
        const double x = (primeVerticalRadius + height) * cosLat * cosLon;
        const double y = (primeVerticalRadius + height) * cosLat * sinLon;
        const double z = (primeVerticalRadius * (1.0 - eccentricitySquared) + height) * sinLat;
        return {x, y, z};
    }

    GeodeticCoordinate ECEFToGeodetic(const geometry::Vec3 &position)
    {
        const double x = position.x;
        const double y = position.y;
        const double z = position.z;

        if (!std::isfinite(x) || !std::isfinite(y) || !std::isfinite(z))
        {
            throw std::invalid_argument("ECEF coordinates must be finite.");
        }
        const double p = std::hypot(x, y);
        if (p == 0.0 && z == 0.0)
        {
            throw std::invalid_argument("ECEF origin has no defined geodetic coordinates.");
        }
        constexpr double pi = 3.14159265358979323846;
        if (p == 0.0)
        {
            const double latitude = (z > 0.0) ? 90.0 : -90.0;
            const double height = std::abs(z) - kWGS84SemiMinorAxis;
            return {latitude, 0.0, height};
        }

        const double a = kWGS84SemiMajorAxis;
        const double e2 = kWGS84FirstEccentricitySquared;
        const double b = kWGS84SemiMinorAxis;
        const double ep2 = kWGS84SecondEccentricitySquared;

        const double longitude = std::atan2(y, x);
        const double theta = std::atan2(z * a, p * b); // bowring aux angle
        const double sinTheta = std::sin(theta);
        const double cosTheta = std::cos(theta);
        const double latitude = std::atan2(z + ep2 * b * sinTheta * sinTheta * sinTheta, p - e2 * a * cosTheta * cosTheta * cosTheta);
        const double sinLat = std::sin(latitude);
        const double cosLat = std::cos(latitude);
        const double primeVerticalRadius = a / std::sqrt(1.0 - e2 * sinLat * sinLat);
        double height;
        if (std::abs(cosLat) > std::abs(sinLat))
        {
            height = p / cosLat - primeVerticalRadius;
        }
        else
        {
            height = z / sinLat - primeVerticalRadius * (1.0 - e2);
        }
        return {latitude * 180.0 / pi, longitude * 180.0 / pi, height};
    }

    LocalTangentFrame ComputeLocalTangentFrame(const GeodeticCoordinate &coordinate)
    {
        const double latitude = coordinate.latitude;
        const double longitude = coordinate.longitude;

        if (!std::isfinite(latitude) || !std::isfinite(longitude) || latitude < -90.0 || latitude > 90.0)
        {
            throw std::invalid_argument("Latitude must be finite and between -90 and 90 degrees, and longitude must be finite.");
        }
        if (!std::isfinite(longitude))
        {
            throw std::invalid_argument("Longitude must be finite.");
        }
        constexpr double pi = 3.14159265358979323846;
        const double latitudeRadians = latitude * pi / 180.0;
        const double longitudeRadians = longitude * pi / 180.0;
        const double sinLat = std::sin(latitudeRadians);
        const double cosLat = std::cos(latitudeRadians);
        const double sinLon = std::sin(longitudeRadians);
        const double cosLon = std::cos(longitudeRadians);
        const geometry::Vec3 east{-sinLon, cosLon, 0.0};
        const geometry::Vec3 up{cosLat * cosLon, cosLat * sinLon, sinLat};
        const geometry::Vec3 north{-sinLat * cosLon, -sinLat * sinLon, cosLat};
        return {east, north, up};
    }

    geometry::Vec3 BearingToECEFDirection(const GeodeticCoordinate &observer, double bearingDegrees)
    {
        if (!std::isfinite(bearingDegrees))
        {
            throw std::invalid_argument("Bearing must be finite.");
        }
        double normalizedBearing = std::fmod(bearingDegrees, 360.0);
        if (normalizedBearing < 0.0)
            normalizedBearing += 360.0;
        constexpr double pi = 3.14159265358979323846;
        const double bearingRadians = normalizedBearing * pi / 180.0;
        const double sinBearing = std::sin(bearingRadians);
        const double cosBearing = std::cos(bearingRadians);
        const LocalTangentFrame frame = ComputeLocalTangentFrame(observer);
        const double x = frame.east.x * sinBearing + frame.north.x * cosBearing;
        const double y = frame.east.y * sinBearing + frame.north.y * cosBearing;
        const double z = frame.east.z * sinBearing + frame.north.z * cosBearing;
        return {x, y, z};
    }

    WGS84BearingPlane ConstructWGS84BearingPlane(const GeodeticCoordinate &observer, double bearingDegrees)
    {
        const geometry::Vec3 observerPosition = GeodeticToECEF(observer);
        const geometry::Vec3 bearingDirection = BearingToECEFDirection(observer, bearingDegrees);
        const geometry::Vec3 normal = geometry::Cross(observerPosition, bearingDirection);
        return {observerPosition, bearingDirection, normal};
    }

    WGS84PlaneIntersection IntersectWGS84BearingPlanes(const WGS84BearingPlane &plane1, const WGS84BearingPlane &plane2)
    {
        constexpr double angularTolerance = 1e-10;
        constexpr double distanceTolerance = 1e-3;

        const geometry::Vec3 &o1 = plane1.observerPosition;
        const geometry::Vec3 &o2 = plane2.observerPosition;

        const geometry::Vec3 &rawN1 = plane1.normal;
        const geometry::Vec3 &rawN2 = plane2.normal;

        const auto isFinite = [](const geometry::Vec3 &v)
        {
            return std::isfinite(v.x) && std::isfinite(v.y) && std::isfinite(v.z);
        };

        if (!isFinite(o1) || !isFinite(o2) || !isFinite(rawN1) || !isFinite(rawN2))
        {
            throw std::invalid_argument("Observer positions and plane normals must be finite.");
        }

        if (rawN1.IsNearlyZero() || rawN2.IsNearlyZero())
        {
            throw std::invalid_argument("Plane normals must not be nearly zero.");
        }

        const geometry::Vec3 n1 = rawN1.Normalize();
        const geometry::Vec3 n2 = rawN2.Normalize();
        const geometry::Vec3 direction = geometry::Cross(n1, n2);
        const double denominator = geometry::Dot(direction, direction);
        const auto zeroVector = geometry::Vec3{0.0, 0.0, 0.0};

        if (direction.Length() <= angularTolerance)
        {
            const double alignment = geometry::Dot(n1, n2);
            double c1 = geometry::Dot(n1, o1);
            double c2 = geometry::Dot(n2, o2);
            if (alignment < 0.0)
                c2 = -c2;
            const bool coincident = std::abs(c1 - c2) <= distanceTolerance;
            return {coincident ? PlaneIntersectionStatus::Coincident : PlaneIntersectionStatus::Parallel, zeroVector, zeroVector};
        }
        const double c1 = geometry::Dot(n1, o1);
        const double c2 = geometry::Dot(n2, o2);
        const geometry::Vec3 crossN2Direction = geometry::Cross(n2, direction);
        const geometry::Vec3 crossDirectionN1 = geometry::Cross(direction, n1);

        const geometry::Vec3 point{(c1 * crossN2Direction.x + c2 * crossDirectionN1.x) / denominator,
                                   (c1 * crossN2Direction.y + c2 * crossDirectionN1.y) / denominator,
                                   (c1 * crossN2Direction.z + c2 * crossDirectionN1.z) / denominator};
        return {PlaneIntersectionStatus::Intersecting, point, direction.Normalize()};
    }

    WGS84EllipsoidIntersection IntersectLineWithWGS84Ellipsoid(const geometry::Vec3 &linePoint, const geometry::Vec3 &lineDirection)
    {
        const auto isFinite = [](const geometry::Vec3 &v)
        {
            return std::isfinite(v.x) && std::isfinite(v.y) && std::isfinite(v.z);
        };
        if (!isFinite(linePoint) || !isFinite(lineDirection))
        {
            throw std::invalid_argument("Line point and direction must be finite.");
        }
        if (lineDirection.IsNearlyZero())
        {
            throw std::invalid_argument("Line direction must not be nearly zero.");
        }
        const geometry::Vec3 d = lineDirection.Normalize();
        const double a = kWGS84SemiMajorAxis;
        const double b = kWGS84SemiMinorAxis;
        const double aSquared = a * a;
        const double bSquared = b * b;
        const double px = linePoint.x;
        const double py = linePoint.y;
        const double pz = linePoint.z;
        const double dx = d.x;
        const double dy = d.y;
        const double dz = d.z;
        const double A = (dx * dx + dy * dy) / aSquared + (dz * dz) / bSquared;
        const double B = 2.0 * (px * dx + py * dy) / aSquared + 2.0 * (pz * dz) / bSquared;
        const double C = (px * px + py * py) / aSquared + (pz * pz) / bSquared - 1.0;
        if (!std::isfinite(A) || !std::isfinite(B) || !std::isfinite(C) || A <= 0.0)
        {
            throw std::invalid_argument("CLine produces invalid ellipsoid intersection coefficients..");
        }
        double discriminant = B * B - 4.0 * A * C;
        const double discriminantScale = 64.0 * std::abs(4.0 * A * C);
        const double discriminantTolerance = 64.0 * std::numeric_limits<double>::epsilon() * discriminantScale;
        if (discriminant < -discriminantTolerance)
        {
            return {
                EllipsoidIntersectionStatus::NoIntersection,
                {0.0, 0.0, 0.0},
                {0.0, 0.0, 0.0}};
        }
        if (std::abs(discriminant) <= discriminantTolerance)
        {
            const double t = -B / (2.0 * A);
            const geometry::Vec3 point = {px + t * dx, py + t * dy, pz + t * dz};
            return {
                EllipsoidIntersectionStatus::Tangent,
                point,
                point};
        }
        const double sqrtDiscriminant = std::sqrt(discriminant);
        const double q = -0.5 * (B + std::copysign(sqrtDiscriminant, B));
        const double t1 = q / A;
        const double t2 = C / q;
        if (!std::isfinite(t1) || !std::isfinite(t2))
        {
            throw std::runtime_error("llipsoid intersection produced non-finite roots.");
        }
        const double firstT = std::min(t1, t2);
        const double secondT = std::max(t1, t2);
        const geometry::Vec3 firstPoint = {px + firstT * dx, py + firstT * dy, pz + firstT * dz};
        const geometry::Vec3 secondPoint = {px + secondT * dx, py + secondT * dy, pz + secondT * dz};
        return {
            EllipsoidIntersectionStatus::TwoIntersections,
            firstPoint,
            secondPoint};
    }
}
