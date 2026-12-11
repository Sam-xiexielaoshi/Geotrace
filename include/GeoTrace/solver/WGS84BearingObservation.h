#pragma once
#include "GeoTrace/geodesy/WGS84.h"

namespace geotrace::solver
{
    struct WGS84BearingObservation
    {
        geodesy::GeodeticCoordinate observer;
        double bearingDegrees;
        double weight{1.0};
    };
}