#include "GeoTrace/geodesy/WGS84.h"
#include <cmath>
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

    WGS8BearingPlane ConstructWGS84BearingPlane(const GeodeticCoordinate &observer, double bearingDegrees)
    {
        const geometry::Vec3 observerPosition = GeodeticToECEF(observer);
        const geometry::Vec3 bearingDirection = BearingToECEFDirection(observer, bearingDegrees);
        const geometry::Vec3 normal = geometry::Cross(observerPosition, bearingDirection);
        return {observerPosition, bearingDirection, normal};
    }
}