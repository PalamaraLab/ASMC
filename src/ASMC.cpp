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

#include "ASMC.hpp"
#include "HmmUtils.hpp"

#include <fmt/format.h>

#include <algorithm>
#include <cctype>
#include <exception>
#include <iostream>
#include <stdexcept>
#include <string>

namespace
{

/**
 * The number of sites in [from, to), where to = 0 means the end of the chromosome: the number of columns decodePairs
 * reports.
 *
 * @throws std::runtime_error unless 0 <= from < to <= numSites
 */
long int numSitesInWindow(const unsigned from, unsigned to, const int numSites)
{
  const auto lastSite = static_cast<unsigned>(numSites);
  if (to == 0u) {
    to = lastSite;
  }
  if (from >= to || to > lastSite) {
    throw std::runtime_error(
        fmt::format("Require 0 <= from < to <= sequenceLength but got 0 <= {} < {} <= {}\n", from, to, lastSite));
  }
  return static_cast<long int>(to - from);
}

/**
 * The output file root for the string constructor: outFileRoot, or inFileRoot if it is empty.
 *
 * The decoding mode comes after the output root, so ASMC(root, dq, "sequence") would otherwise write to "sequence" and
 * silently decode sequence data in array mode.
 *
 * @throws std::invalid_argument if outFileRoot is a decoding mode name, in any case
 */
std::string outFileRootOrDefault(const std::string& inFileRoot, const std::string& outFileRoot)
{
  std::string lowerCase = outFileRoot;
  std::transform(lowerCase.begin(), lowerCase.end(), lowerCase.begin(),
                 [](const unsigned char c) { return static_cast<char>(std::tolower(c)); });
  if (lowerCase == "array" || lowerCase == "sequence") {
    throw std::invalid_argument(fmt::format("The output file root is \"{}\", which is a decoding mode. Pass the "
                                            "decoding mode as the fourth argument, decoding_mode, instead.",
                                            outFileRoot));
  }
  return outFileRoot.empty() ? inFileRoot : outFileRoot;
}

} // namespace

ASMC::ASMC::ASMC(DecodingParams params) : mParams{std::move(params)}, mHmm{Data{mParams}, mParams}
{
  setStorePerPairPosteriorMean(true);
}

ASMC::ASMC::ASMC(DecodingParams params, Data data) : mParams{std::move(params)}, mHmm{std::move(data), mParams}
{
  setStorePerPairPosteriorMean(true);
}

ASMC::ASMC::ASMC(const std::string& inFileRoot, const std::string& decodingQuantFile, const std::string& outFileRoot,
                 const std::string& decodingMode)
    : mParams{inFileRoot,
              decodingQuantFile,
              outFileRootOrDefault(inFileRoot, outFileRoot),
              1,
              1,
              decodingMode,
              false,
              true,
              false,
              false,
              0.f,
              true,
              false,
              "",
              false,
              true,
              true},
      mHmm{Data{mParams}, mParams}
{
  setStorePerPairPosteriorMean(true);
}

DecodingParams ASMC::ASMC::getDecodingParams()
{
  return mParams;
}

unsigned long ASMC::ASMC::getDiploidSampleSize()
{
  return data().sampleSize;
}

unsigned long ASMC::ASMC::getHaploidSampleSize()
{
  return data().haploidSampleSize;
}

int ASMC::ASMC::getNumSites()
{
  return data().sites;
}

std::vector<int> ASMC::ASMC::getPhysicalPositions()
{
  return data().physicalPositions;
}

std::vector<float> ASMC::ASMC::getGeneticPositions()
{
  return data().geneticPositions;
}

DecodingReturnValues ASMC::ASMC::decodeAllInJob()
{
  std::cout << "Decoding job " << mParams.jobInd << " of " << mParams.jobs << "\n\n";

  std::cout << "Will decode " << mParams.decodingModeString << " data." << std::endl;
  std::cout << "Output will have prefix: " << mParams.outFileRoot << std::endl;

  if (mParams.compress) {
    std::cout << "Will use classic emission model (no CSFS)." << std::endl;
  } else {
    std::cout << "Minimum marker distance to use CSFS is set to " << mParams.skipCSFSdistance << "." << std::endl;
  }

  if (mParams.useAncestral) {
    std::cout << "Assuming ancestral alleles are correctly encoded." << std::endl;
  }

  if (mParams.doPosteriorSums) {
    std::cout << "Will output sum of posterior tables for all pairs." << std::endl;
  }

  if (mParams.doMajorMinorPosteriorSums) {
    std::cout << "Will output sum of posterior tables for all pairs, partitioned by major/minor alleles." << std::endl;
  }

  mHmm.decodeAll(mParams.jobs, mParams.jobInd);
  return mHmm.getDecodingReturnValues();
}

void ASMC::ASMC::decodePairs(const unsigned from, const unsigned to, const float cmBurnIn)
{
  const unsigned long numInd = data().individuals.size();
  const unsigned long numHap = 2ul * numInd;
  const unsigned long numPairs = 2ul * numInd * numInd - numInd;

  std::vector<unsigned long> hapIndicesA;
  hapIndicesA.reserve(numPairs);

  std::vector<unsigned long> hapIndicesB;
  hapIndicesB.reserve(numPairs);

  for (auto indA = 0ul; indA < numHap; ++indA) {
    for (auto indB = 0ul; indB < indA; ++indB) {
      hapIndicesA.push_back(indA);
      hapIndicesB.push_back(indB);
    }
  }

  assert(numPairs == hapIndicesA.size());

  decodePairs(hapIndicesA, hapIndicesB, from, to, cmBurnIn);
}

void ASMC::ASMC::decodePairs(const std::vector<unsigned long>& hapIndicesA,
                             const std::vector<unsigned long>& hapIndicesB,
                             const unsigned from, const unsigned to, const float cmBurnIn)
{
  if (hapIndicesA.empty() || hapIndicesA.size() != hapIndicesB.size()) {
    throw std::runtime_error(
        fmt::format("Vector of A indices ({}) must be the same size as vector of B indices ({}).\n", hapIndicesA.size(),
                    hapIndicesB.size()));
  }

  // The checkpointed path gives bit-identical posterior means and MAPs, with O(sqrt(sites)) memory instead of full
  // alpha and beta tables, so use it whenever nothing else is requested
  if (mHmm.canDecodeCheckpointed()) {
    decodePairsParallel(hapIndicesA, hapIndicesB, from, to, cmBurnIn, /*nThreads=*/1);
    return;
  }

  mHmm.startDecodePairsResults(hapIndicesA, hapIndicesB, numSitesInWindow(from, to, data().sites));
  mHmm.decodeHapPairs(hapIndicesA, hapIndicesB, from, to, cmBurnIn);
  mHmm.finishDecoding();
  mHmm.getDecodePairsReturnStruct().finaliseCalculations();
}

void ASMC::ASMC::decodePairsParallel(const std::vector<unsigned long>& hapIndicesA,
                                     const std::vector<unsigned long>& hapIndicesB,
                                     const unsigned from, const unsigned to, const float cmBurnIn, int nThreads)
{
  if (hapIndicesA.empty() || hapIndicesA.size() != hapIndicesB.size()) {
    throw std::runtime_error(
        fmt::format("Vector of A indices ({}) must be the same size as vector of B indices ({}).\n", hapIndicesA.size(),
                    hapIndicesB.size()));
  }
  mHmm.startDecodePairsResults(hapIndicesA, hapIndicesB, numSitesInWindow(from, to, data().sites));
  mHmm.decodeHapPairsParallel(hapIndicesA, hapIndicesB, from, to, cmBurnIn, nThreads);
  mHmm.getDecodePairsReturnStruct().finaliseCalculations();
}

void ASMC::ASMC::decodePairs(const std::vector<std::string>& hapIdsA, const std::vector<std::string>& hapIdsB,
                             const unsigned from, const unsigned to, const float cmBurnIn)
{
  if (hapIdsA.size() != hapIdsB.size()) {
    throw std::runtime_error(fmt::format("Vector of A IDs ({}) must be the same size as vector of B IDs ({}).\n",
                                         hapIdsA.size(), hapIdsB.size()));
  }

  std::vector<unsigned long> hapsIndicesA;
  std::vector<unsigned long> hapsIndicesB;

  hapsIndicesA.resize(hapIdsA.size());
  hapsIndicesB.resize(hapIdsB.size());

  for (auto i = 0ul; i < hapIdsA.size(); ++i) {
    auto [strIdA, hapA] = asmc::combinedIdToIndPlusHap(hapIdsA.at(i));
    auto [strIdB, hapB] = asmc::combinedIdToIndPlusHap(hapIdsB.at(i));

    unsigned long indIdA = asmc::getIndIdxFromIdString(data().IIDList, strIdA);
    unsigned long indIdB = asmc::getIndIdxFromIdString(data().IIDList, strIdB);

    hapsIndicesA.at(i) = asmc::dipToHapId(indIdA, hapA);
    hapsIndicesB.at(i) = asmc::dipToHapId(indIdB, hapB);
  }

  decodePairs(hapsIndicesA, hapsIndicesB, from, to, cmBurnIn);
}

DecodePairsReturnStruct ASMC::ASMC::getCopyOfResults()
{
  return mHmm.getDecodePairsReturnStruct();
}

const DecodePairsReturnStruct& ASMC::ASMC::getRefOfResults()
{
  return mHmm.getDecodePairsReturnStruct();
}

std::shared_ptr<DecodePairsReturnStruct> ASMC::ASMC::shareResults()
{
  return mHmm.shareDecodePairsReturnStruct();
}

const std::vector<float>& ASMC::ASMC::getExpectedTimes()
{
  return mHmm.getDecodingQuantities().expectedTimes;
}

void ASMC::ASMC::setStorePerPairPosteriorMean(bool storePerPairPosteriorMean)
{
  mHmm.setStorePerPairPosteriorMean(storePerPairPosteriorMean);
}

void ASMC::ASMC::setWritePerPairPosteriorMean(bool writePerPairPosteriorMean)
{
  mHmm.setWritePerPairPosteriorMean(writePerPairPosteriorMean);
}

void ASMC::ASMC::setStorePerPairMap(bool storePerPairMAP)
{
  mHmm.setStorePerPairMap(storePerPairMAP);
}

void ASMC::ASMC::setWritePerPairMap(bool writePerPairMAP)
{
  mHmm.setWritePerPairMap(writePerPairMAP);
}

void ASMC::ASMC::setStorePerPairPosterior(bool storePerPairPosterior)
{
  mHmm.setStorePerPairPosterior(storePerPairPosterior);
}

void ASMC::ASMC::setStoreSumOfPosterior(bool storeSumOfPosterior)
{
  mHmm.setStoreSumOfPosterior(storeSumOfPosterior);
}

void ASMC::ASMC::loadSubsetGenotypes(const int8_t* haplotypes, int numSubsetHaps)
{
  mHmm.loadSubsetGenotypes(haplotypes, numSubsetHaps);
}

void ASMC::ASMC::clearGenotypes()
{
  mHmm.clearGenotypes();
}
