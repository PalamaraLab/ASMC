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

#include <fstream>
#include <limits>
#include <stdexcept>
#include <utility>
#include <vector>

#include "ASMC.hpp"
#include "HMM.hpp"
#include "test_fixtures.hpp"

namespace
{

const char* const arrayRoot = ASMC_DATA_DIR "/examples/asmc/exampleFile.n300.array";
const char* const decodingQuantities = ASMC_DATA_DIR "/decoding_quantities/30-100-2000_CEU.decodingQuantities.gz";

/// ASMC parameters for job 8 of 1000 on the n300 array example, which decodes about 45 of the 44,850 pairs
DecodingParams smallJobParams(const std::string& expectedCoalTimesFile = "")
{
  return DecodingParams(arrayRoot, decodingQuantities, "", /*_jobs=*/1000, /*_jobInd=*/8, "array", false, true, false,
                        false, std::numeric_limits<float>::quiet_NaN(), /*_doPosteriorSums=*/true, false,
                        expectedCoalTimesFile, false, /*_doMajorMinorPosteriorSums=*/true);
}

} // namespace

TEST_CASE("HMM::decode over a one-site window", "[HMM]")
{
  const DecodingParams params(arrayRoot, decodingQuantities);
  HMM hmm(Data(params), params);
  const PairObservations obs = hmm.makePairObs(1, 0, 2, 0);

  const std::vector<std::vector<float>> posterior = hmm.decode(obs, 0u, 1u);
  float sumAtFirstSite = 0.f;
  for (const std::vector<float>& posteriorOfState : posterior) {
    sumAtFirstSite += posteriorOfState.at(0);
  }
  REQUIRE(sumAtFirstSite == Catch::Approx(1.f));

  REQUIRE_THROWS_AS(hmm.decode(obs, 1u, 1u), std::invalid_argument);
  REQUIRE_THROWS_AS(hmm.decode(obs, 0u, 1000000u), std::invalid_argument);
}

TEST_CASE("makePairObs rejects haplotypes other than 1 or 2, and individuals out of range", "[HMM]")
{
  const DecodingParams params(arrayRoot, decodingQuantities);
  HMM hmm(Data(params), params);
  const auto numIndividuals = static_cast<unsigned>(hmm.getData().individuals.size());

  // A 0-based haplotype used to select the second haplotype of the individual without complaint
  CHECK_THROWS_AS(hmm.makePairObs(0, 0, 1, 1), std::invalid_argument);
  CHECK_THROWS_AS(hmm.makePairObs(1, 0, 3, 1), std::invalid_argument);
  CHECK_THROWS_AS(hmm.makePairObs(1, numIndividuals, 1, 0), std::out_of_range);
  CHECK_NOTHROW(hmm.makePairObs(2, numIndividuals - 1, 1, 0));
}

TEST_CASE("compressed emissions do not need enough samples for the CSFS", "[HMM]")
{
  // The tiny dataset has 4 haplotypes, fewer than the CSFS needs. compress used to leave usingCSFS on, so the HMM
  // refused the data even though it never uses the CSFS.
  asmc::test::TempDirectory temp;
  const auto input = asmc::test::writeTinyAsmcInputRoot(temp);
  const std::string dq = ASMC_DATA_DIR "/decoding_quantities/10-20-2000_CEU.decodingQuantities.gz";

  const DecodingParams csfsParams(input.root, dq);
  CHECK_THROWS_AS(HMM(Data(csfsParams), csfsParams), std::runtime_error);

  const DecodingParams compressParams(input.root, dq, "", 1, 1, "array", false, true, /*_compress=*/true);
  CHECK_NOTHROW(HMM(Data(compressParams), compressParams));
}

TEST_CASE("HMM::decode over a window is zero outside it, not NaN", "[HMM]")
{
  const DecodingParams params(arrayRoot, decodingQuantities);
  HMM hmm(Data(params), params);
  const std::vector<std::vector<float>> posterior = hmm.decode(hmm.makePairObs(1, 0, 2, 0), 100u, 200u);

  for (std::size_t site = 0; site < posterior.front().size(); ++site) {
    float sum = 0.f;
    for (const std::vector<float>& posteriorOfState : posterior) {
      sum += posteriorOfState.at(site);
    }
    INFO("site " << site);
    REQUIRE(sum == Catch::Approx(site >= 100 && site < 200 ? 1.f : 0.f).margin(1e-5));
  }
}

TEST_CASE("each stored output of decodePairs is filled whatever else is requested", "[HMM]")
{
  const std::vector<unsigned long> hapsA = {0ul, 2ul, 17ul};
  const std::vector<unsigned long> hapsB = {1ul, 5ul, 230ul};
  const DecodingParams params(arrayRoot, decodingQuantities);

  // Every output stored, as a reference
  ASMC::ASMC everything(params);
  everything.setStorePerPairMap(true);
  everything.setStorePerPairPosterior(true);
  everything.setStoreSumOfPosterior(true);
  everything.decodePairs(hapsA, hapsB);
  const DecodePairsReturnStruct& expected = everything.getRefOfResults();

  ASMC::ASMC asmc(params);
  asmc.setStorePerPairPosteriorMean(false);

  SECTION("MAPs without posterior means")
  {
    // The sum of posteriors makes decodePairs use the full-table path
    asmc.setStorePerPairMap(true);
    asmc.setStoreSumOfPosterior(true);
    asmc.decodePairs(hapsA, hapsB);
    REQUIRE((asmc.getRefOfResults().perPairMAPs == expected.perPairMAPs).all());
    REQUIRE(asmc.getRefOfResults().perPairPosteriorMeans.size() == 0);
  }

  SECTION("the sum of posteriors on its own")
  {
    asmc.setStoreSumOfPosterior(true);
    asmc.decodePairs(hapsA, hapsB);
    REQUIRE((asmc.getRefOfResults().sumOfPosteriors == expected.sumOfPosteriors).all());
    REQUIRE(asmc.getRefOfResults().perPairIndices == expected.perPairIndices);
  }

  SECTION("posteriors without posterior means or MAPs")
  {
    asmc.setStorePerPairPosterior(true);
    asmc.decodePairs(hapsA, hapsB);
    const DecodePairsReturnStruct& results = asmc.getRefOfResults();
    REQUIRE(results.perPairIndices == expected.perPairIndices);
    for (std::size_t pair = 0; pair < hapsA.size(); ++pair) {
      REQUIRE((results.perPairPosteriors.at(pair) == expected.perPairPosteriors.at(pair)).all());
    }
  }
}

TEST_CASE("major/minor posterior sums partition the posterior sums", "[HMM]")
{
  ASMC::ASMC asmc(smallJobParams());
  const DecodingReturnValues sums = asmc.decodeAllInJob();

  // Heterozygous pairs go to sumOverPairs01, so it is not empty
  REQUIRE(sums.sumOverPairs01.sum() > 0.f);
  const Eigen::ArrayXXf partitionTotal = sums.sumOverPairs00 + sums.sumOverPairs01 + sums.sumOverPairs11;
  REQUIRE(((partitionTotal - sums.sumOverPairs).abs() <= 1e-4f * sums.sumOverPairs.abs().maxCoeff()).all());
}

TEST_CASE("decodeAll with a job that has no pairs", "[HMM]")
{
  // 150 individuals give 2 * 150^2 - 150 = 44,850 pairs, so job 1 of 44,851 has none
  const DecodingParams params(arrayRoot, decodingQuantities);
  HMM hmm(Data(params), params);
  REQUIRE_NOTHROW(hmm.decodeAll(44851, 1));
}

TEST_CASE("decodeAll throws if it cannot open the FastSMC output file", "[HMM]")
{
  DecodingParams params;
  params.decodingQuantFile = ASMC_DATA_DIR "/decoding_quantities/10-20-2000_CEU.decodingQuantities.gz";
  params.inFileRoot = ASMC_DATA_DIR "/examples/fastsmc/example";
  params.outFileRoot = "/nonexistent-directory/out";
  params.FastSMC = true;
  params.hashing = true;
  params.validateParamsFastSMC();

  HMM hmm(Data(params), params);
  REQUIRE_THROWS_AS(hmm.decodeAll(params.jobs, params.jobInd), std::runtime_error);
}

TEST_CASE("an expected coalescence times file must have one interval per state", "[HMM]")
{
  const asmc::test::TempDirectory temp;
  const std::string timesFile = temp.file("times.txt").string();
  {
    std::ofstream out(timesFile);
    out << "0\t10\t20\n20\t30\t40\n";
  }
  REQUIRE_THROWS_AS(ASMC::ASMC(smallJobParams(timesFile)), std::invalid_argument);
}

TEST_CASE("decodeAllInJob works on a new ASMC object, and after decodePairs", "[HMM]")
{
  // The ASMC constructors turn on per-pair posterior-mean storage, which only decodePairs fills
  ASMC::ASMC fresh(smallJobParams());
  const DecodingReturnValues expected = fresh.decodeAllInJob();

  // decodePairs leaves a window and burn-in behind, which decodeAllInJob must not reuse
  ASMC::ASMC reused(smallJobParams());
  reused.decodePairs({0ul, 2ul}, {1ul, 3ul}, 100u, 200u, 1.f);
  const DecodingReturnValues actual = reused.decodeAllInJob();

  REQUIRE(actual.sumOverPairs.rows() == expected.sumOverPairs.rows());
  REQUIRE(actual.sumOverPairs.cols() == expected.sumOverPairs.cols());
  REQUIRE((actual.sumOverPairs == expected.sumOverPairs).all());
}

TEST_CASE("decodePairs with a start and no end decodes to the last site", "[HMM]")
{
  const DecodingParams params(arrayRoot, decodingQuantities);
  ASMC::ASMC toLastSite(params);
  toLastSite.decodePairs({0ul, 2ul}, {1ul, 3ul}, 6000u, 0u);
  ASMC::ASMC explicitEnd(params);
  explicitEnd.decodePairs({0ul, 2ul}, {1ul, 3ul}, 6000u, static_cast<unsigned>(explicitEnd.getNumSites()));

  const auto& expected = explicitEnd.getRefOfResults().perPairPosteriorMeans;
  const auto& actual = toLastSite.getRefOfResults().perPairPosteriorMeans;
  REQUIRE(actual.cols() == expected.cols());
  REQUIRE((actual == expected).all());
}

TEST_CASE("test hmm functions", "[HMM]")
{
  DecodingParams params(
      ASMC_DATA_DIR "/examples/asmc/exampleFile.n300.array",
      ASMC_DATA_DIR "/decoding_quantities/30-100-2000_CEU.decodingQuantities.gz");

  Data data(params);
  HMM hmm(data, params);

  REQUIRE(data.individuals.size() > 20);

  SECTION("test decode pair summarize")
  {
    PairObservations pairObs = hmm.makePairObs(1, 0, 2, 0);
    std::vector<std::vector<float>> decodeResult = hmm.decode(pairObs);
    std::pair<std::vector<float>, std::vector<float>> decodeSummary = hmm.decodeSummarize(pairObs);
    // check that the MAP and posterior mean are the same length
    REQUIRE(decodeSummary.first.size() == decodeSummary.second.size());
    REQUIRE(decodeSummary.first.size() == decodeResult[0].size());
  }

  SECTION("test decode pair")
  {
    REQUIRE(hmm.getBatchBuffer().size() == 0);
    hmm.decodePair(0, 9);
    REQUIRE(hmm.getBatchBuffer().size() == 4);
    hmm.decodePair(1, 1);
    REQUIRE(hmm.getBatchBuffer().size() == 5);
  }

  SECTION("test decode pairs")
  {
    REQUIRE(hmm.getBatchBuffer().size() == 0);
    hmm.decodePairs({ 0, 1 }, { 9, 1 });
    REQUIRE(hmm.getBatchBuffer().size() == 5);
  }

  SECTION("test finishDecoding")
  {
    REQUIRE(hmm.getBatchBuffer().size() == 0);
    hmm.decodePair(0, 9);
    REQUIRE(hmm.getBatchBuffer().size() == 4);
    hmm.finishDecoding();
    REQUIRE(hmm.getBatchBuffer().size() == 0);
  }

  SECTION("test fill up buffer")
  {
    // default batch size is 64
    for (int i = 1; i <= 64 / 4; ++i) {
      hmm.decodePair(0, i);
    }

    // buffer should be empty now
    REQUIRE(hmm.getBatchBuffer().size() == 0);
  }
}
