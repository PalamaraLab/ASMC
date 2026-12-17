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
#include <catch2/matchers/catch_matchers_string.hpp>

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

#include "DecodingParams.hpp"

using Catch::Matchers::ContainsSubstring;

namespace
{

/// Run DecodingParams::processCommandLineArgsFastSMC on `options`, preceded by a program name and the two mandatory
/// options, as main() would receive them from the command line.
bool parseFastSmcCommandLine(DecodingParams& params, const std::vector<std::string>& options)
{
  std::vector<std::string> args = {"FastSMC", "--inFileRoot", "in", "--outFileRoot", "out"};
  args.insert(args.end(), options.begin(), options.end());

  std::vector<char*> argv;
  argv.reserve(args.size());
  for (auto& arg : args) {
    argv.push_back(arg.data());
  }
  return params.processCommandLineArgsFastSMC(static_cast<int>(argv.size()), argv.data());
}

} // namespace

TEST_CASE("test DecodingParams", "[DecodingParams]")
{
  std::string inFileRoot = ASMC_DATA_DIR "/examples/asmc/exampleFile.n300.array";
  std::string decodingQuantFile = ASMC_DATA_DIR "/decoding_quantities/30-100-2000_CEU.decodingQuantities.gz";

  SECTION("test array folded") {
    DecodingParams params(inFileRoot, decodingQuantFile);
    REQUIRE(params.decodingMode == DecodingMode::arrayFolded);
    REQUIRE(params.compress == false);
  }

  SECTION("test sequence folded") {
    DecodingParams params(inFileRoot, decodingQuantFile,
        "", // _outFileRoot
        1, // _jobs
        1, // _jobInd
        "sequence", // _decodingModeString, override default
        false, // _decodingSequence
        true, // _usingCSFS
        true, // _compress, override default
        false, // _useAncestral
        std::numeric_limits<float>::quiet_NaN() // _skipCSFSdistance, override default
    );
    REQUIRE(params.decodingMode == DecodingMode::sequenceFolded);
    REQUIRE(params.compress == true);
  }

  SECTION("test sequence") {
    DecodingParams params(inFileRoot, decodingQuantFile,
        "", // _outFileRoot
        1, // _jobs
        1, // _jobInd
        "sequence", // _decodingModeString, override default
        false, // _decodingSequence
        true, // _usingCSFS
        false, // _compress
        true // _useAncestral, override default
    );
    REQUIRE(params.decodingMode == DecodingMode::sequence);
  }
}

TEST_CASE("FastSMC command line honours --mode", "[DecodingParams]")
{
  DecodingParams params;

  SECTION("array by default")
  {
    REQUIRE(parseFastSmcCommandLine(params, {}));
    CHECK_FALSE(params.decodingSequence);
    CHECK(params.decodingMode == DecodingMode::arrayFolded);
  }

  SECTION("sequence when requested")
  {
    REQUIRE(parseFastSmcCommandLine(params, {"--mode", "sequence"}));
    CHECK(params.decodingSequence);
    CHECK(params.decodingMode == DecodingMode::sequenceFolded);
  }
}

TEST_CASE("FastSMC options that default to on can be turned off", "[DecodingParams]")
{
  DecodingParams params;

  SECTION("on by default")
  {
    REQUIRE(parseFastSmcCommandLine(params, {}));
    CHECK(params.hashing);
    CHECK(params.outputIbdSegmentLength);
    CHECK(params.doPerPairMAP);
    CHECK(params.doPerPairPosteriorMean);
  }

  SECTION("a bare flag still turns an option on")
  {
    REQUIRE(parseFastSmcCommandLine(params, {"--hashing"}));
    CHECK(params.hashing);
  }

  SECTION("=0 turns an option off")
  {
    REQUIRE(parseFastSmcCommandLine(
        params, {"--hashing=0", "--segmentLength=0", "--perPairMAP=0", "--perPairPosteriorMeans=0"}));
    CHECK_FALSE(params.hashing);
    CHECK_FALSE(params.outputIbdSegmentLength);
    CHECK_FALSE(params.doPerPairMAP);
    CHECK_FALSE(params.doPerPairPosteriorMean);
  }
}

TEST_CASE("compress works without setting skipCSFSdistance", "[DecodingParams]")
{
  const std::string inFileRoot = ASMC_DATA_DIR "/examples/asmc/exampleFile.n300.array";
  const std::string decodingQuantFile = ASMC_DATA_DIR "/decoding_quantities/30-100-2000_CEU.decodingQuantities.gz";
  const float nan = std::numeric_limits<float>::quiet_NaN();

  SECTION("ASMC constructor with the default distance")
  {
    const DecodingParams params(inFileRoot, decodingQuantFile, "", 1, 1, "array", false, true, /*_compress=*/true);
    CHECK(std::isinf(params.skipCSFSdistance));
  }

  SECTION("ASMC constructor with an explicit distance is rejected")
  {
    CHECK_THROWS_AS(DecodingParams(inFileRoot, decodingQuantFile, "", 1, 1, "array", false, true, /*_compress=*/true,
                                   false, /*_skipCSFSdistance=*/0.1f),
                    std::invalid_argument);
  }

  SECTION("FastSMC parameters can be validated more than once")
  {
    DecodingParams params(inFileRoot, decodingQuantFile, "out", /*_fastSMC=*/true);
    params.compress = true;
    params.skipCSFSdistance = nan;
    CHECK_NOTHROW(params.validateParamsFastSMC());
    CHECK_NOTHROW(params.validateParamsFastSMC());
    CHECK(std::isinf(params.skipCSFSdistance));
  }
}

TEST_CASE("usingCSFS = false turns the CSFS off, and usingCSFS records whether it is used", "[DecodingParams]")
{
  const std::string inFileRoot = ASMC_DATA_DIR "/examples/asmc/exampleFile.n300.array";
  const std::string decodingQuantFile = ASMC_DATA_DIR "/decoding_quantities/30-100-2000_CEU.decodingQuantities.gz";

  SECTION("usingCSFS = false with the default distance is the same as compress")
  {
    // The default distance of 0 used to turn usingCSFS back on, so it did nothing
    const DecodingParams params(inFileRoot, decodingQuantFile, "", 1, 1, "array", false, /*_usingCSFS=*/false);
    CHECK(std::isinf(params.skipCSFSdistance));
    CHECK_FALSE(params.usingCSFS);
  }

  SECTION("usingCSFS = false with an explicit distance is rejected")
  {
    CHECK_THROWS_AS(DecodingParams(inFileRoot, decodingQuantFile, "", 1, 1, "array", false, /*_usingCSFS=*/false, false,
                                   false, /*_skipCSFSdistance=*/0.1f),
                    std::invalid_argument);
  }

  SECTION("compress leaves usingCSFS off")
  {
    const DecodingParams params(inFileRoot, decodingQuantFile, "", 1, 1, "array", false, true, /*_compress=*/true);
    CHECK_FALSE(params.usingCSFS);
  }

  SECTION("by default the CSFS is used at every site")
  {
    const DecodingParams params(inFileRoot, decodingQuantFile);
    CHECK(params.skipCSFSdistance == 0.f);
    CHECK(params.usingCSFS);
  }
}

TEST_CASE("invalid parameters throw instead of exiting", "[DecodingParams]")
{
  const std::string inFileRoot = ASMC_DATA_DIR "/examples/asmc/exampleFile.n300.array";
  const std::string decodingQuantFile = ASMC_DATA_DIR "/decoding_quantities/30-100-2000_CEU.decodingQuantities.gz";

  CHECK_THROWS_WITH(DecodingParams(inFileRoot, decodingQuantFile, "", 1, 1, "nonsense"),
                    ContainsSubstring("Unknown decoding mode \"nonsense\""));
  CHECK_THROWS_AS(DecodingParams(inFileRoot, decodingQuantFile, "out", /*_fastSMC=*/false), std::invalid_argument);

  DecodingParams params;
  CHECK_FALSE(parseFastSmcCommandLine(params, {"--mode", "nonsense"}));
}

namespace
{

/// ASMC options that DecodingParams::processOptions checks, with the error that a bad combination gives
struct AsmcOptionsCase {
  const char* description;
  int jobs;
  int jobInd;
  const char* mode;
  bool usingCSFS;
  bool compress;
  bool useAncestral;
  float skipCSFSdistance;
  const char* expectedError;
};

/// A change to valid FastSMC parameters, with the error that DecodingParams::validateParamsFastSMC then gives
struct FastSmcOptionsCase {
  const char* description;
  void (*change)(DecodingParams&);
  const char* expectedError;
};

} // namespace

TEST_CASE("invalid ASMC option combinations are rejected", "[DecodingParams]")
{
  const float unset = std::numeric_limits<float>::quiet_NaN();
  const std::vector<AsmcOptionsCase> cases = {
      {"unknown mode", 1, 1, "nonsense", true, false, false, unset, "Unknown decoding mode \"nonsense\""},
      {"compress with ancestral alleles", 1, 1, "sequence", true, true, true, unset,
       "--compress & --useAncestral cannot be used together"},
      {"compress with a CSFS distance", 1, 1, "array", true, true, false, 0.1f,
       "--compress & --skipCSFSdistance cannot be used together"},
      {"no CSFS with a CSFS distance", 1, 1, "array", false, false, false, 0.1f,
       "usingCSFS = false & --skipCSFSdistance cannot be used together"},
      {"jobs set but jobInd not", 2, 0, "array", true, false, false, unset,
       "--jobs and --jobInd must either both be set or both be unset"},
      {"jobInd set but jobs not", 0, 1, "array", true, false, false, unset,
       "--jobs and --jobInd must either both be set or both be unset"},
      {"jobInd above jobs", 2, 3, "array", true, false, false, unset,
       "--jobInd must be between 1 and --jobs inclusive"},
      {"negative jobInd", 2, -1, "array", true, false, false, unset, "--jobInd must be between 1 and --jobs inclusive"},
      {"negative jobs and jobInd", -2, -1, "array", true, false, false, unset,
       "--jobInd must be between 1 and --jobs inclusive"},
  };

  for (const AsmcOptionsCase& c : cases) {
    INFO(c.description);
    CHECK_THROWS_WITH(DecodingParams("in", "dq", "", c.jobs, c.jobInd, c.mode, false, c.usingCSFS, c.compress,
                                     c.useAncestral, c.skipCSFSdistance),
                      ContainsSubstring(c.expectedError));
  }
}

TEST_CASE("invalid FastSMC option combinations are rejected", "[DecodingParams]")
{
  const std::vector<FastSmcOptionsCase> cases = {
      {"not FastSMC", [](DecodingParams& p) { p.FastSMC = false; }, "FastSMC flag is false"},
      {"hashing within one window", [](DecodingParams& p) { p.withinOnly = true; },
       "hashing & withinOnly cannot be used together"},
      {"zero time with hashing", [](DecodingParams& p) { p.time = 0; }, "time must be a positive integer"},
      {"zero batch size", [](DecodingParams& p) { p.batchSize = 0; }, "must be a positive multiple of the SIMD lane"},
      {"negative batch size", [](DecodingParams& p) { p.batchSize = -32; },
       "must be a positive multiple of the SIMD lane"},
      {"compress with ancestral alleles",
       [](DecodingParams& p) {
         p.compress = true;
         p.useAncestral = true;
       },
       "compress & useAncestral cannot be used together"},
      {"compress with a CSFS distance",
       [](DecodingParams& p) {
         p.compress = true;
         p.skipCSFSdistance = 0.1f;
       },
       "compress & skipCSFSdistance cannot be used together"},
      {"unknown mode", [](DecodingParams& p) { p.decodingModeString = "nonsense"; },
       "Unknown decoding mode \"nonsense\""},
      {"jobs set but jobInd not", [](DecodingParams& p) { p.jobInd = 0; },
       "jobs and jobInd must either both be set or both be unset"},
      {"jobInd set but jobs not", [](DecodingParams& p) { p.jobs = 0; },
       "jobs and jobInd must either both be set or both be unset"},
      {"jobInd above jobs",
       [](DecodingParams& p) {
         p.jobs = 4;
         p.jobInd = 5;
       },
       "jobInd must be between 1 and jobs inclusive"},
      {"negative jobs and jobInd",
       [](DecodingParams& p) {
         p.jobs = -4;
         p.jobInd = -1;
       },
       "jobInd must be between 1 and jobs inclusive"},
      {"jobs not a square", [](DecodingParams& p) { p.jobs = 2; }, "You should use either 1 or 4"},
      {"recall below 0", [](DecodingParams& p) { p.recallThreshold = -1; }, "recall must be between 0 and 3"},
      {"recall above 3", [](DecodingParams& p) { p.recallThreshold = 4; }, "recall must be between 0 and 3"},
  };

  for (const FastSmcOptionsCase& c : cases) {
    INFO(c.description);
    DecodingParams params("in", "dq", "out", /*_fastSMC=*/true);
    c.change(params);
    CHECK_THROWS_WITH(params.validateParamsFastSMC(), ContainsSubstring(c.expectedError));
  }
}

TEST_CASE("options that need another option turn it on, or turn off what they rule out", "[DecodingParams]")
{
  SECTION("ASMC: an expected coalescence times file needs per-pair posterior means")
  {
    const DecodingParams params("in", "dq", "", 1, 1, "array", false, true, false, false,
                                std::numeric_limits<float>::quiet_NaN(), false, /*_doPerPairPosteriorMean=*/false,
                                /*_expectedCoalTimesFile=*/"intervals.txt");
    CHECK(params.doPerPairPosteriorMean);
  }

  SECTION("FastSMC: hashing only needs hashing, and rules out per-pair ages")
  {
    DecodingParams params("in", "dq", "out", /*_fastSMC=*/true);
    params.hashing = false;
    params.hashingOnly = true;
    REQUIRE(params.doPerPairMAP);
    REQUIRE(params.doPerPairPosteriorMean);

    params.validateParamsFastSMC();
    CHECK(params.hashing);
    CHECK_FALSE(params.doPerPairMAP);
    CHECK_FALSE(params.doPerPairPosteriorMean);
  }

  SECTION("FastSMC: time need not be positive without hashing")
  {
    DecodingParams params("in", "dq", "out", /*_fastSMC=*/true);
    params.hashing = false;
    params.time = 0;
    CHECK_NOTHROW(params.validateParamsFastSMC());
  }
}
