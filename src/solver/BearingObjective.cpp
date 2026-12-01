#include "GeoTrace/solver/BearingObjective.h"
#include "GeoTrace/geodesy/GeoCoordinate.h"

#include <cmath>
#include <stdexcept>

namespace geotrace::solver
{
    std::vector<double> BearingResiduals(const geometry::Vec3 &candidate, const std::vector<BearingObservation> &observations)
    {
        std::vector<double> residuals;
        residuals.reserve(observations.size());
        for (const auto &observation : observations)
        {
            const geometry::Vec3 observerPosition = geodesy::LatLonToECEF(observation.observer);
            const geometry::Vec3 bearingDirection = geodesy::BearingToDirection(observation.observer, observation.bearingDegrees);
            const geometry::Vec3 predictedTangent = geodesy::TargetTangentDirection(observerPosition, candidate);
            const double cosine = geometry::Dot(bearingDirection, predictedTangent);
            const double sine = geometry::Dot(observerPosition, geometry::Cross(bearingDirection, predictedTangent));
            residuals.push_back(std::atan2(sine, cosine));
        }
        return residuals;
    }

    double BearingError(const geometry::Vec3 &candidate, const std::vector<BearingObservation> &observations)
    {
        double totalError = 0.0;
        for(const auto &observation : observations)
        {
            if(!std::isfinite(observation.weight) || observation.weight <= 0.0)
            {
                throw std::invalid_argument("Bearing observation weights must be finite and positive.");
            }
        }
        const std::vector<double> residuals = BearingResiduals(candidate, observations);
        for (size_t i = 0; i < residuals.size(); ++i)
        {
            totalError += observations[i].weight * residuals[i] * residuals[i];
        }
        return totalError;
    }

}