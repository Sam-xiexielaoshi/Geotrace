#include "GeoTrace/solver/WGS84CandidateGenerator.h"
#include "GeoTrace/geometry/Vec3.h"
#include <cmath>
#include <stdexcept>
#include <vector>

namespace geotrace::solver
{
    std::vector<WGS84Candidate> GenerateWGS84Candidates(const std::vector<WGS84BearingObservation> &observations)
    {
        if (observations.size() < 2)
        {
            throw std::invalid_argument("At least two observations are required to generate candidates.");
        }
        for (const auto &observation : observations)
        {
            if (!std::isfinite(observation.weight) || observation.weight <= 0.0)
            {
                throw std::invalid_argument("Observation weights must be positive and finite.");
            }
        }
        std::vector<geodesy::WGS84BearingPlane> planes;
        planes.reserve(observations.size());

        for (const auto &observation : observations)
        {
            planes.push_back(geodesy::ConstructWGS84BearingPlane(observation.observer, observation.bearingDegrees));
        }

        std::vector<WGS84Candidate> candidates;
        for (std::size_t i = 0; i < planes.size(); ++i)
        {
            for (std::size_t j = i + 1; j < planes.size(); ++j)
            {
                const auto planeIntersection = geodesy::IntersectWGS84BearingPlanes(planes[i], planes[j]);
                if (planeIntersection.status != geodesy::PlaneIntersectionStatus::Intersecting)
                    continue;
                const auto ellipsoidIntersection = geodesy::IntersectLineWithWGS84Ellipsoid(planeIntersection.point, planeIntersection.direction);
                const auto addCandidate = [&](const geometry::Vec3 &point)
                {
                    candidates.push_back({geodesy::ECEFToGeodetic(point), i, j});
                };
                switch (ellipsoidIntersection.status)
                {
                case geodesy::EllipsoidIntersectionStatus::NoIntersection:
                    break;

                case geodesy::EllipsoidIntersectionStatus::Tangent:
                    addCandidate(ellipsoidIntersection.firstPoint);
                    break;

                case geodesy::EllipsoidIntersectionStatus::TwoIntersections:
                    addCandidate(ellipsoidIntersection.firstPoint);
                    addCandidate(ellipsoidIntersection.secondPoint);
                    break;
                }
            }
        }
        return candidates;
    }
}