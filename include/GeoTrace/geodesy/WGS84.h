#pragma once

#include "GeoTrace/geometry/Vec3.h"

namespace geotrace::geodesy
{
    // all dist in m and wgs84 reference ellipsoid param.
    inline constexpr double kWGS84SemiMajorAxis = 6378137.0;
    inline constexpr double kWGS84InverseFlattening = 298.257223563;
    inline constexpr double kWGS84Flattening = 1.0 / kWGS84InverseFlattening;
    inline constexpr double kWGS84SemiMinorAxis = kWGS84SemiMajorAxis * (1.0 - kWGS84Flattening);
    inline constexpr double kWGS84FirstEccentricitySquared = (2.0 - kWGS84Flattening) * kWGS84Flattening;
    inline constexpr double kWGS84SecondEccentricitySquared = (kWGS84SemiMajorAxis * kWGS84SemiMajorAxis - kWGS84SemiMinorAxis * kWGS84SemiMinorAxis) / (kWGS84SemiMinorAxis * kWGS84SemiMinorAxis);

    struct GeodeticCoordinate
    {
        double latitude;
        double longitude;
        double heightMeters{0.0};
    };

    struct LocalTangentFrame
    {
        geometry::Vec3 east;
        geometry::Vec3 north;
        geometry::Vec3 up;
    };

    struct WGS8BearingPlane
    {
        geometry::Vec3 observerPosition;
        geometry::Vec3 bearingDirection;
        geometry::Vec3 normal;
    };

    // convertingf geodetic coord to wgs84 ecef coord, return cartesian coods measured in meters
    geometry::Vec3 GeodeticToECEF(const GeodeticCoordinate &coordinate);
    GeodeticCoordinate ECEFToGeodetic(const geometry::Vec3 &position);
    LocalTangentFrame ComputeLocalTangentFrame(const GeodeticCoordinate &coordinate);
    geometry::Vec3 BearingToECEFDirection(const GeodeticCoordinate &observer, double bearingDegrees);
    WGS8BearingPlane ConstructWGS84BearingPlane(const GeodeticCoordinate &observer, double bearingDegrees);
}