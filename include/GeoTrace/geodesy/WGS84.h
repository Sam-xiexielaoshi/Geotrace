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

    struct WGS84BearingPlane
    {
        geometry::Vec3 observerPosition;
        geometry::Vec3 bearingDirection;
        geometry::Vec3 normal;
    };

    enum class PlaneIntersectionStatus
    {
        Intersecting,
        Parallel,
        Coincident
    };

    struct WGS84PlaneIntersection
    {
        PlaneIntersectionStatus status;
        geometry::Vec3 point;
        geometry::Vec3 direction;
    };

    enum class EllipsoidIntersectionStatus
    {
        NoIntersection,
        Tangent,
        TwoIntersections
    };

    struct WGS84EllipsoidIntersection
    {
        EllipsoidIntersectionStatus status;
        geometry::Vec3 firstPoint;
        geometry::Vec3 secondPoint;
    };

    // convertingf geodetic coord to wgs84 ecef coord, return cartesian coods measured in meters
    geometry::Vec3 GeodeticToECEF(const GeodeticCoordinate &coordinate);
    GeodeticCoordinate ECEFToGeodetic(const geometry::Vec3 &position);
    LocalTangentFrame ComputeLocalTangentFrame(const GeodeticCoordinate &coordinate);
    geometry::Vec3 BearingToECEFDirection(const GeodeticCoordinate &observer, double bearingDegrees);
    WGS84BearingPlane ConstructWGS84BearingPlane(const GeodeticCoordinate &observer, double bearingDegrees);
    WGS84PlaneIntersection IntersectWGS84BearingPlanes(const WGS84BearingPlane &plane1, const WGS84BearingPlane &plane2);
    WGS84EllipsoidIntersection IntersectLineWithWGS84Ellipsoid(const geometry::Vec3 &linePoint, const geometry::Vec3 &lineDirection);

}