#include <catch2/catch_test_macros.hpp>

#include "GeoTrace/solver/WGS84CandidateGenerator.h"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <vector>

using namespace geotrace;
using namespace geotrace::solver;

namespace
{
    WGS84BearingObservation MakeObservation(
        double latitude,
        double longitude,
        double bearingDegrees,
        double weight = 1.0)
    {
        return {
            {latitude, longitude, 0.0},
            bearingDegrees,
            weight};
    }

    TEST_CASE(
        "M16.1: WGS84 candidate generation requires at least two observations",
        "[WGS84][CandidateGeneration]")
    {
        SECTION("Empty observations are rejected")
        {
            const std::vector<WGS84BearingObservation> observations;

            REQUIRE_THROWS_AS(
                GenerateWGS84Candidates(observations),
                std::invalid_argument);
        }

        SECTION("A single observation is rejected")
        {
            const std::vector<WGS84BearingObservation> observations = {
                MakeObservation(0.0, 0.0, 45.0)};

            REQUIRE_THROWS_AS(
                GenerateWGS84Candidates(observations),
                std::invalid_argument);
        }
    }

    TEST_CASE(
        "M16.1: WGS84 candidate generation rejects invalid weights",
        "[WGS84][CandidateGeneration]")
    {
        SECTION("Zero weight is rejected")
        {
            const std::vector<WGS84BearingObservation> observations = {
                MakeObservation(0.0, 0.0, 45.0, 0.0),
                MakeObservation(1.0, 1.0, 90.0)};

            REQUIRE_THROWS_AS(
                GenerateWGS84Candidates(observations),
                std::invalid_argument);
        }

        SECTION("Negative weight is rejected")
        {
            const std::vector<WGS84BearingObservation> observations = {
                MakeObservation(0.0, 0.0, 45.0, -1.0),
                MakeObservation(1.0, 1.0, 90.0)};

            REQUIRE_THROWS_AS(
                GenerateWGS84Candidates(observations),
                std::invalid_argument);
        }

        SECTION("NaN weight is rejected")
        {
            const std::vector<WGS84BearingObservation> observations = {
                MakeObservation(
                    0.0, 0.0, 45.0,
                    std::numeric_limits<double>::quiet_NaN()),
                MakeObservation(1.0, 1.0, 90.0)};

            REQUIRE_THROWS_AS(
                GenerateWGS84Candidates(observations),
                std::invalid_argument);
        }

        SECTION("Infinite weight is rejected")
        {
            const std::vector<WGS84BearingObservation> observations = {
                MakeObservation(
                    0.0, 0.0, 45.0,
                    std::numeric_limits<double>::infinity()),
                MakeObservation(1.0, 1.0, 90.0)};

            REQUIRE_THROWS_AS(
                GenerateWGS84Candidates(observations),
                std::invalid_argument);
        }
    }

    TEST_CASE(
        "M16.1: Two WGS84 observations generate ellipsoid candidates",
        "[WGS84][CandidateGeneration]")
    {
        const std::vector<WGS84BearingObservation> observations = {
            MakeObservation(0.0, 0.0, 90.0),
            MakeObservation(0.0, 90.0, 0.0)};

        const auto candidates = GenerateWGS84Candidates(observations);

        REQUIRE(candidates.size() == 2);

        // Both candidates must lie on the WGS84 ellipsoid.
        for (const auto &candidate : candidates)
        {
            const auto ecef = geodesy::GeodeticToECEF(candidate.position);

            const double a = geodesy::kWGS84SemiMajorAxis;
            const double b = geodesy::kWGS84SemiMinorAxis;

            const double ellipsoidValue =
                (ecef.x * ecef.x + ecef.y * ecef.y) / (a * a) +
                (ecef.z * ecef.z) / (b * b);

            // REQUIRE(ellipsoidValue == Catch::Approx(1.0).margin(1e-10));
            REQUIRE(std::abs(ellipsoidValue - 1.0) < 1e-10);
        }
        // Both candidates should lie on the equator,
        // at opposite longitudes of +/- 90 degrees.
        for (const auto &candidate : candidates)
        {
            REQUIRE(std::abs(candidate.position.latitude) < 1e-8);

            REQUIRE(
                std::abs(std::abs(candidate.position.longitude) - 90.0) < 1e-8);

            REQUIRE(std::abs(candidate.position.heightMeters) < 1e-6);
        }

        // Both candidates must retain their generating observation indices.
        REQUIRE(candidates[0].observationIndexA == 0);
        REQUIRE(candidates[0].observationIndexB == 1);

        REQUIRE(candidates[1].observationIndexA == 0);
        REQUIRE(candidates[1].observationIndexB == 1);
    }

    TEST_CASE(
        "M16.1: Three WGS84 observations process all unique pairs",
        "[WGS84][CandidateGeneration]")
    {
        const std::vector<WGS84BearingObservation> observations = {
            MakeObservation(0.0, 0.0, 90.0),
            MakeObservation(0.0, 90.0, 0.0),
            MakeObservation(0.0, 180.0, 0.0)};

        const auto candidates = GenerateWGS84Candidates(observations);

        // Each of the three pairs should generate two candidates.
        REQUIRE(candidates.size() == 6);

        // Verify that all three unique pairs are represented.
        bool pair01 = false;
        bool pair02 = false;
        bool pair12 = false;

        for (const auto &candidate : candidates)
        {
            if (candidate.observationIndexA == 0 &&
                candidate.observationIndexB == 1)
                pair01 = true;

            if (candidate.observationIndexA == 0 &&
                candidate.observationIndexB == 2)
                pair02 = true;

            if (candidate.observationIndexA == 1 &&
                candidate.observationIndexB == 2)
                pair12 = true;
        }

        REQUIRE(pair01);
        REQUIRE(pair02);
        REQUIRE(pair12);
    }

    TEST_CASE(
        "M16.1: Parallel or coincident bearing planes are skipped",
        "[WGS84][CandidateGeneration]")
    {
        // Both observations define the equatorial plane.
        const std::vector<WGS84BearingObservation> observations = {
            MakeObservation(0.0, 0.0, 90.0),
            MakeObservation(0.0, 180.0, 90.0)};

        const auto candidates = GenerateWGS84Candidates(observations);

        REQUIRE(candidates.empty());
    }

    TEST_CASE(
        "M16.1: Invalid bearings are rejected",
        "[WGS84][CandidateGeneration]")
    {
        const std::vector<WGS84BearingObservation> observations = {
            MakeObservation(0.0, 0.0, 90.0),
            MakeObservation(0.0, 90.0,
                            std::numeric_limits<double>::quiet_NaN())};

        REQUIRE_THROWS(
            GenerateWGS84Candidates(observations));
    }

    TEST_CASE(
        "M16.1: Invalid observer coordinates are rejected",
        "[WGS84][CandidateGeneration]")
    {
        const std::vector<WGS84BearingObservation> observations = {
            MakeObservation(0.0, 0.0, 90.0),
            MakeObservation(100.0, 90.0, 0.0)};

        REQUIRE_THROWS(
            GenerateWGS84Candidates(observations));
    }

}
