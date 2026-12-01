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

        if(!std::isfinite(latitude) || latitude < -90.0 || latitude > 90.0)
        {
            throw std::invalid_argument("Latitdute must be finite and between -90 and 90 degrees.");
        }
        if(!std::isfinite(longitude))
        {
            throw std::invalid_argument("Longitude must be finite.");
        }
        if(!std::isfinite(height))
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
}