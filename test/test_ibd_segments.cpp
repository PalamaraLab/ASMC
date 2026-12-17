//    This file is part of ASMC, developed by Pier Francesco Palamara.
//
//    ASMC is free software: you can redistribute it and/or modify
//    it under the terms of the GNU General Public License as published by
//    the Free Software Foundation, either version 3 of the License, or
//    (at your option) any later version.
//
//    ASMC is distributed in the hope that it will be useful,
//    but WITHOUT ANY WARRANTY; without even the implied warranty of
//    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//    GNU General Public License for more details.
//
//    You should have received a copy of the GNU General Public License
//    along with ASMC.  If not, see <https://www.gnu.org/licenses/>.

#include <catch2/catch_test_macros.hpp>

#include <cmath>
#include <vector>

#include "IbdSegments.hpp"
#include "test_fixtures.hpp"

namespace
{

/// A segment as reported by IbdSegmentTracker, copied so that it outlives the report
struct ReportedSegment {
  unsigned firstSite;
  unsigned lastSite;
  float ibdProbabilitySum;
  std::vector<float> summedPosterior;
};

/// One site fed to the tracker
struct Site {
  int ibdClass;
  float ibdProbability;
  std::vector<float> posterior;
};

/// Feed sites firstSite, firstSite + 1, ... to a tracker summing numStates states, and return the segments reported
std::vector<ReportedSegment> segmentsOf(const std::vector<Site>& sites, const std::size_t numStates,
                                        const unsigned firstSite = 0u)
{
  std::vector<ReportedSegment> reported;
  const auto record = [&reported](const asmc::IbdSegment& segment) {
    reported.push_back({segment.firstSite, segment.lastSite, segment.ibdProbabilitySum, segment.summedPosterior});
  };

  asmc::IbdSegmentTracker tracker(numStates);
  for (std::size_t i = 0; i < sites.size(); ++i) {
    const Site& site = sites[i];
    tracker.addSite(firstSite + static_cast<unsigned>(i), site.ibdClass, site.ibdProbability, site.posterior, record);
  }
  tracker.finish(record);
  return reported;
}

constexpr int none = asmc::noIbdClass;

} // namespace

TEST_CASE("ibdClass at, just above and just below each threshold", "[IbdSegments]")
{
  const float threshold = 1e-3f;
  for (const auto& [multiple, expectedClass] :
       std::vector<std::pair<float, int>>{{1000.f, 0}, {100.f, 1}, {10.f, 2}, {1.f, 3}}) {
    INFO("multiple " << multiple);
    const float boundary = multiple * threshold;
    CHECK(asmc::ibdClass(boundary, threshold) == expectedClass);
    CHECK(asmc::ibdClass(std::nextafter(boundary, 1.f), threshold) == expectedClass);
    CHECK(asmc::ibdClass(std::nextafter(boundary, 0.f), threshold) == (expectedClass == 3 ? none : expectedClass + 1));
  }
  CHECK(asmc::ibdClass(0.f, threshold) == none);
}

TEST_CASE("readSitePosterior reads one pair's site from a padded batch", "[IbdSegments]")
{
  // Two pairs, 3 states, 2 sites, padded to a batch of 4
  const auto pairA = asmc::test::makePosteriorMatrix({{0.1f, 0.2f}, {0.3f, 0.4f}, {0.6f, 0.4f}});
  const auto pairB = asmc::test::makePosteriorMatrix({{0.5f, 0.7f}, {0.25f, 0.2f}, {0.25f, 0.1f}});
  const Eigen::ArrayXf batch = asmc::test::makeBatchedPosteriorBuffer({pairA, pairB}, /*paddedBatchSize=*/4);
  constexpr int numStates = 3;
  constexpr int batchSize = 4;

  SECTION("the whole posterior, with the first two states below the IBD threshold")
  {
    std::vector<float> sitePosterior(3);
    const float ibdProbability = asmc::readSitePosterior(batch, 1, numStates, batchSize, /*pair=*/1, 2u, sitePosterior);
    CHECK(sitePosterior == std::vector<float>{0.7f, 0.2f, 0.1f});
    CHECK(ibdProbability == 0.7f + 0.2f);
  }

  SECTION("only the IBD probability")
  {
    std::vector<float> sitePosterior;
    CHECK(asmc::readSitePosterior(batch, 0, numStates, batchSize, /*pair=*/0, 1u, sitePosterior) == 0.1f);
  }

  SECTION("more states tracked than below the IBD threshold")
  {
    std::vector<float> sitePosterior(2);
    CHECK(asmc::readSitePosterior(batch, 0, numStates, batchSize, /*pair=*/0, 1u, sitePosterior) == 0.1f);
    CHECK(sitePosterior == std::vector<float>{0.1f, 0.3f});
  }
}

TEST_CASE("IbdSegmentTracker turns runs of sites in one IBD class into segments", "[IbdSegments]")
{
  SECTION("no segment")
  {
    CHECK(segmentsOf({{none, 0.f, {}}, {none, 0.f, {}}}, 0).empty());
  }

  SECTION("a single segment, with its IBD probability and posterior summed over its sites")
  {
    const auto segments = segmentsOf(
        {{none, 0.1f, {1.f, 0.f}}, {2, 0.2f, {0.5f, 0.5f}}, {2, 0.3f, {0.25f, 0.75f}}, {none, 0.f, {0.f, 1.f}}}, 2,
        /*firstSite=*/10u);
    REQUIRE(segments.size() == 1);
    CHECK(segments[0].firstSite == 11u);
    CHECK(segments[0].lastSite == 12u);
    CHECK(segments[0].ibdProbabilitySum == 0.2f + 0.3f);
    CHECK(segments[0].summedPosterior == std::vector<float>{0.75f, 1.25f});
  }

  SECTION("a segment from the first site to the last is reported by finish")
  {
    const auto segments = segmentsOf({{1, 0.5f, {}}, {1, 0.5f, {}}, {1, 0.5f, {}}}, 0, /*firstSite=*/5u);
    REQUIRE(segments.size() == 1);
    CHECK(segments[0].firstSite == 5u);
    CHECK(segments[0].lastSite == 7u);
    CHECK(segments[0].summedPosterior.empty());
  }

  SECTION("a change of class splits adjacent segments")
  {
    const auto segments = segmentsOf({{0, 0.9f, {}}, {0, 0.9f, {}}, {1, 0.5f, {}}, {3, 0.1f, {}}}, 0);
    REQUIRE(segments.size() == 3);
    CHECK((segments[0].firstSite == 0u && segments[0].lastSite == 1u));
    CHECK((segments[1].firstSite == 2u && segments[1].lastSite == 2u));
    CHECK((segments[2].firstSite == 3u && segments[2].lastSite == 3u));
    CHECK(segments[0].ibdProbabilitySum == 0.9f + 0.9f);
  }

  SECTION("a one-site gap below the threshold also splits segments")
  {
    const auto segments = segmentsOf({{2, 0.2f, {}}, {none, 0.f, {}}, {2, 0.2f, {}}}, 0);
    REQUIRE(segments.size() == 2);
    CHECK(segments[0].lastSite == 0u);
    CHECK(segments[1].firstSite == 2u);
  }

  SECTION("reset drops the open segment, ready for the next pair")
  {
    std::vector<ReportedSegment> reported;
    const auto record = [&reported](const asmc::IbdSegment& segment) {
      reported.push_back({segment.firstSite, segment.lastSite, segment.ibdProbabilitySum, segment.summedPosterior});
    };
    asmc::IbdSegmentTracker tracker(0);
    tracker.addSite(0u, 1, 0.5f, {}, record);
    tracker.reset();
    tracker.finish(record);
    CHECK(reported.empty());
  }
}
