#pragma once
#include "GeoTrace/solver/WGS84BearingObservation.h"
#include <cstddef>
#include <vector>

namespace geotrace::solver
{
    struct WGS84Candidate
    {
        geodesy::GeodeticCoordinate position;
        std::size_t observationIndexA;
        std::size_t observationIndexB;
    };

    std::vector<WGS84Candidate> GenerateWGS84Candidates(const std::vector<WGS84BearingObservation> &observations);
}
