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

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include "Simd.hpp"

#include <Eigen/Core>

TEST_CASE("normalizeAlphaWithBeta leaves a posterior that sums to zero at zero", "[SIMD]")
{
  // Two sites x three states x one batch of pairs, laid out [(site * numStates + state) * batchSize + pair]. Pair 0's
  // alpha is zero at site 1, so its posterior there sums to zero.
  const int batchSize = asmc::getNumSimdLanes();
  constexpr int numStates = 3;
  constexpr int numSites = 2;
  Eigen::ArrayXf alpha = Eigen::ArrayXf::Ones(numSites * numStates * batchSize);
  Eigen::ArrayXf beta = Eigen::ArrayXf::Constant(numSites * numStates * batchSize, 2.f);
  Eigen::ArrayXf scale(numSites * batchSize);
  for (int state = 0; state < numStates; ++state) {
    alpha((numStates + state) * batchSize) = 0.f;
  }

  REQUIRE(asmc::normalizeAlphaWithBeta(alpha, beta, scale, batchSize, numStates, 0, numSites) == 1);
  REQUIRE(alpha.isFinite().all());
  for (int state = 0; state < numStates; ++state) {
    REQUIRE(alpha((numStates + state) * batchSize) == 0.f);
    REQUIRE(alpha(state * batchSize) == Catch::Approx(1.f / 3.f));
  }
}

TEST_CASE("Print runtime SIMD information", "[SIMD]")
{
  asmc::printRuntimeSimdInfo();
}

TEST_CASE("Check batchsize validation", "[SIMD]")
{
  const int numSimdLanes = asmc::getNumSimdLanes();

#ifdef ASMC_SIMD_DISABLED
  REQUIRE(numSimdLanes == 1);
#else
  REQUIRE(numSimdLanes > 1);
#endif

  const int compositeBatchSize = 2 * numSimdLanes;
  const int nonCompositeBatchSize = compositeBatchSize + 1;

  REQUIRE_NOTHROW(asmc::validateBatchSize(compositeBatchSize));

  if (numSimdLanes > 1) {
    REQUIRE_THROWS_AS(asmc::validateBatchSize(nonCompositeBatchSize), std::runtime_error);
  }
}
