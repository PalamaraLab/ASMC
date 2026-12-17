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

#include "HMM.hpp"

#include <algorithm>
#include <cassert>
#include <chrono>
#include <cmath>
#include <exception>
#include <filesystem>
#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <utility>

#include <Eigen/Core>

#include <fmt/format.h>

#include "HmmUtils.hpp"
#include "Simd.hpp"
#include "StringUtils.hpp"
#include "Timer.hpp"

using namespace std;

namespace
{

/**
 * Fill the batched observation indicators for sites [from, to) of a batch of pairs.
 *
 * Each pair's obsBits and homMinorBits must start at `from`: makeBits(obs, from, to) has been applied, or `from` is 0.
 * Both outputs are laid out [site * batchSize + pair] over the whole chromosome; sites outside [from, to) are left
 * unchanged.
 *
 * @param batch the pairs, padded to a multiple of the SIMD lane count
 * @param obsIsZero set to 1 where the pair's observation at the site is 0 (neither carries the minor allele), else 0
 * @param obsIsTwo set to 1 where both haplotypes carry the minor allele, else 0
 */
void fillBatchObservations(const vector<PairObservations>& batch, const unsigned from, const unsigned to,
                           Eigen::Ref<Eigen::ArrayXf> obsIsZero, Eigen::Ref<Eigen::ArrayXf> obsIsTwo)
{
  const auto batchSize = static_cast<long int>(batch.size());
  for (long int pos = from; pos < to; pos++) {
    for (long int pair = 0; pair < batchSize; pair++) {
      obsIsZero[pos * batchSize + pair] = !batch[pair].obsBits[pos - from] ? 1.0f : 0.0f;
      obsIsTwo[pos * batchSize + pair] = batch[pair].homMinorBits[pos - from] ? 1.0f : 0.0f;
    }
  }
}

} // namespace

// read expected times from a file
vector<float> readExpectedTimesFromIntervalsFile(const char* fileName)
{
  FileUtils::AutoGzIfstream br;
  br.openOrExit(fileName);
  string line;
  vector<float> expCoalTimes;
  while (getline(br, line)) {
    vector<string> splitString;
    istringstream iss(line);
    string buf;
    while (iss >> buf)
      splitString.push_back(buf);
    if (splitString.size() != 3) {
      throw std::runtime_error(
          fmt::format("{} should have \"intervalStart\texpectedCoalescentTime\tintervalEnd\" on each line", fileName));
    }
    expCoalTimes.push_back(StringUtils::stof(splitString[1]));
  }
  return expCoalTimes;
}

// constructor
HMM::HMM(Data _data, const DecodingParams& _decodingParams, int _scalingSkip)
    : data(std::move(_data)), m_decodingQuant(_decodingParams.decodingQuantFile), decodingParams(_decodingParams),
      scalingSkip(_scalingSkip)
{

  if (decodingParams.hashing && !decodingParams.FastSMC) {
    cerr << "Identification only is not yet supported Cannot have hashing==true and FastSMC==false.\n";
    exit(1);
  }

  asmc::printRuntimeSimdInfo();

  outFileRoot = decodingParams.outFileRoot;
  expectedCoalTimesFile = decodingParams.expectedCoalTimesFile;
  sequenceLength = data.sites;
  states = m_decodingQuant.states;
  useCSFSatThisPosition = vector<bool>(sequenceLength, false);
  emission1AtSite = vector<vector<float>>(sequenceLength, vector<float>(states));
  emission0minus1AtSite = vector<vector<float>>(sequenceLength, vector<float>(states));
  emission2minus0AtSite = vector<vector<float>>(sequenceLength, vector<float>(states));
  prepareEmissions();

  for (const auto& [distance, table] : m_decodingQuant.Bvectors) {
    m_maxTransitionDistance = std::max(m_maxTransitionDistance, distance);
  }
  warnOfLongMarkerGaps();

  m_batchSize = decodingParams.batchSize;
  asmc::validateBatchSize(m_batchSize);

  for (int i = 0; i < m_batchSize; i++) {
    fromBatch.push_back(0);
    toBatch.push_back(sequenceLength);
  }

  // get state threshold
  stateThreshold = getStateThreshold();
  // probabilityThreshold = (1./decodingQuant->states)*stateThreshold;

  probabilityThreshold = 0.f;
  for (int i = 0; i < stateThreshold; i++) {
    probabilityThreshold += m_decodingQuant.initialStateProb.at(i);
  }

  if (decodingParams.noConditionalAgeEstimates) {
    ageThreshold = states;
  } else {
    ageThreshold = stateThreshold;
  }

  startBatch = sequenceLength;
  endBatch = 0;

  // allocate buffers (alpha/beta are lazy-allocated on first sequential decode,
  // so parallel checkpointed path avoids the O(T*S*bs) allocation)
  m_allZeros.resize(sequenceLength * m_batchSize);
  m_allZeros.setZero();

  updateOutputStructures();

  // output for python interface (TODO: not sure if this is the right place)
  m_decodingReturnValues.sites = data.sites;
  m_decodingReturnValues.states = m_decodingQuant.states;
  m_decodingReturnValues.siteWasFlippedDuringFolding = data.siteWasFlippedDuringFolding;
}

float HMM::transitionKey(const float recDist) const
{
  return std::min(recDist, m_maxTransitionDistance);
}

void HMM::warnOfLongMarkerGaps() const
{
  long int numLongGaps = 0;
  for (long int pos = 1; pos < sequenceLength; pos++) {
    const float recDist =
        asmc::roundMorgans(data.geneticPositions[pos] - data.geneticPositions[pos - 1], precision, minGenetic);
    if (recDist > m_maxTransitionDistance) {
      ++numLongGaps;
    }
  }
  if (numLongGaps > 0) {
    std::cerr << fmt::format("Warning: {} marker gaps are longer than {} cM, the longest the decoding quantities "
                             "cover. They are decoded as if they were {} cM, which gives the same transitions to "
                             "within about e^-9.\n",
                             numLongGaps, 100.f * m_maxTransitionDistance, 100.f * m_maxTransitionDistance);
  }
}

PairObservations HMM::makePairObs(int_least8_t iHap, unsigned int ind1, int_least8_t jHap, unsigned int ind2)
{
  // makeBits picks genotype1 for haplotype 1 and genotype2 for anything else, so a 0-based haplotype would silently
  // select the wrong one
  if ((iHap != 1 && iHap != 2) || (jHap != 1 && jHap != 2)) {
    throw std::invalid_argument(
        fmt::format("Haplotypes must be 1 or 2 (the first or second of an individual), but got {} and {}",
                    static_cast<int>(iHap), static_cast<int>(jHap)));
  }
  if (ind1 >= data.individuals.size() || ind2 >= data.individuals.size()) {
    throw std::out_of_range(
        fmt::format("Individuals must be below {}, but got {} and {}", data.individuals.size(), ind1, ind2));
  }

  PairObservations ret;
  ret.iHap = iHap;
  ret.jHap = jHap;
  ret.iInd = ind1;
  ret.jInd = ind2;

  //\todo: ideally all calls to makeBits would be in one place, but hashing calls are in addToBatch and runLastBatch
  // because this is where from and to can be calculated
  const bool makeBitsOnWholeSequence = !(decodingParams.FastSMC && decodingParams.hashing);
  if (makeBitsOnWholeSequence) {
    makeBits(ret, 0, sequenceLength);
  }

  return ret;
}

void HMM::makeBits(PairObservations& obs, unsigned from, unsigned to)
{
  unsigned iInd = obs.iInd;
  unsigned jInd = obs.jInd;
  obs.obsBits =
      asmc::subsetXorVec(obs.iHap == 1 ? data.individuals[iInd].genotype1 : data.individuals[iInd].genotype2,
                         obs.jHap == 1 ? data.individuals[jInd].genotype1 : data.individuals[jInd].genotype2, from, to);
  obs.homMinorBits =
      asmc::subsetAndVec(obs.iHap == 1 ? data.individuals[iInd].genotype1 : data.individuals[iInd].genotype2,
                         obs.jHap == 1 ? data.individuals[jInd].genotype1 : data.individuals[jInd].genotype2, from, to);
}

void HMM::prepareEmissions()
{
  undistinguishedCounts = data.calculateUndistinguishedCounts(m_decodingQuant.CSFSSamples);

  // usingCSFS is checked as well as the distance because Python can switch it off after the parameters were resolved
  if (decodingParams.usingCSFS && decodingParams.skipCSFSdistance < std::numeric_limits<float>::infinity()) {
    // Site 0 uses the CSFS, so the spacing is measured from it
    useCSFSatThisPosition[0] = true;
    float lastGenCSFSwasUsed = data.geneticPositions[0];
    for (int pos = 1; pos < sequenceLength; pos++) {
      if (data.geneticPositions[pos] - lastGenCSFSwasUsed >= decodingParams.skipCSFSdistance) {
        // this position is a CSFS position
        useCSFSatThisPosition[pos] = true;
        lastGenCSFSwasUsed = data.geneticPositions[pos];
      }
    }
  }
  for (int pos = 0; pos < sequenceLength; pos++) {
    if (useCSFSatThisPosition[pos]) {
      int undistAtThisSiteFor0dist = undistinguishedCounts[pos][0];
      int undistAtThisSiteFor1dist = undistinguishedCounts[pos][1];
      int undistAtThisSiteFor2dist = undistinguishedCounts[pos][2];
      if (decodingParams.foldData) {
        // working with folded data
        for (int k = 0; k < states; k++) {
          if (undistAtThisSiteFor1dist >= 0) {
            emission1AtSite[pos][k] = decodingParams.decodingSequence
                                          ? m_decodingQuant.foldedCSFSmap[undistAtThisSiteFor1dist][1][k]
                                          : m_decodingQuant.foldedAscertainedCSFSmap[undistAtThisSiteFor1dist][1][k];
          } else {
            emission1AtSite[pos][k] = 0.f;
          }
          emission0minus1AtSite[pos][k] =
              decodingParams.decodingSequence
                  ? (m_decodingQuant.foldedCSFSmap[undistAtThisSiteFor0dist][0][k] - emission1AtSite[pos][k])
                  : (m_decodingQuant.foldedAscertainedCSFSmap[undistAtThisSiteFor0dist][0][k] -
                     emission1AtSite[pos][k]);
          if (undistAtThisSiteFor2dist >= 0) {
            emission2minus0AtSite[pos][k] =
                decodingParams.decodingSequence
                    ? (m_decodingQuant.foldedCSFSmap[undistAtThisSiteFor2dist][0][k] -
                       m_decodingQuant.foldedCSFSmap[undistAtThisSiteFor0dist][0][k])
                    : (m_decodingQuant.foldedAscertainedCSFSmap[undistAtThisSiteFor2dist][0][k] -
                       m_decodingQuant.foldedAscertainedCSFSmap[undistAtThisSiteFor0dist][0][k]);
          } else {
            emission2minus0AtSite[pos][k] =
                decodingParams.decodingSequence
                    ? (0 - m_decodingQuant.foldedCSFSmap[undistAtThisSiteFor0dist][0][k])
                    : (0 - m_decodingQuant.foldedAscertainedCSFSmap[undistAtThisSiteFor0dist][0][k]);
          }
        }
      } else {
        // working with unfolded data
        for (int k = 0; k < states; k++) {
          if (undistAtThisSiteFor1dist >= 0) {
            emission1AtSite[pos][k] = decodingParams.decodingSequence
                                          ? m_decodingQuant.CSFSmap[undistAtThisSiteFor1dist][1][k]
                                          : m_decodingQuant.ascertainedCSFSmap[undistAtThisSiteFor1dist][1][k];
          } else {
            emission1AtSite[pos][k] = 0.f;
          }
          float emission0AtThisSiteAndState = 0.f;
          if (undistAtThisSiteFor0dist >= 0) {
            emission0AtThisSiteAndState = decodingParams.decodingSequence
                                              ? m_decodingQuant.CSFSmap[undistAtThisSiteFor0dist][0][k]
                                              : m_decodingQuant.ascertainedCSFSmap[undistAtThisSiteFor0dist][0][k];
          }
          emission0minus1AtSite[pos][k] = emission0AtThisSiteAndState - emission1AtSite[pos][k];
          if (undistAtThisSiteFor2dist >= 0) {
            int dist = 2;
            int undist = undistAtThisSiteFor2dist;
            if (undistAtThisSiteFor2dist == m_decodingQuant.CSFSSamples - 2) {
              // for monomorphic derived, fold to CSFS[0][0]
              dist = 0;
              undist = 0;
            }
            emission2minus0AtSite[pos][k] =
                decodingParams.decodingSequence
                    ? (m_decodingQuant.CSFSmap[undist][dist][k] - emission0AtThisSiteAndState)
                    : (m_decodingQuant.ascertainedCSFSmap[undist][dist][k] - emission0AtThisSiteAndState);
          } else {
            emission2minus0AtSite[pos][k] = 0 - emission0AtThisSiteAndState;
          }
        }
      }
    } else {
      // this position is not a CSFS position
      for (int k = 0; k < states; k++) {
        emission1AtSite[pos][k] = decodingParams.decodingSequence ? m_decodingQuant.classicEmissionTable[1][k]
                                                                  : m_decodingQuant.compressedEmissionTable[1][k];
        emission0minus1AtSite[pos][k] =
            decodingParams.decodingSequence
                ? (m_decodingQuant.classicEmissionTable[0][k] - m_decodingQuant.classicEmissionTable[1][k])
                : (m_decodingQuant.compressedEmissionTable[0][k] - m_decodingQuant.compressedEmissionTable[1][k]);
        // emission2 = emission0
        emission2minus0AtSite[pos][k] = 0.f;
      }
    }
  }
}

void HMM::resetDecoding()
{
  const unsigned seqFrom = *std::min_element(fromBatch.begin(), fromBatch.end());
  const unsigned seqTo = *std::max_element(toBatch.begin(), toBatch.end());

  const unsigned from = asmc::getFromPosition(data.geneticPositions, seqFrom, mCmBurnIn);
  const unsigned to = asmc::getToPosition(data.geneticPositions, seqTo, mCmBurnIn);

  const unsigned seqLen = to - from;

  if (m_writePerPairPosteriorMean && !decodingParams.FastSMC) {
    if (foutPosteriorMeanPerPair) {
      foutPosteriorMeanPerPair.close();
    }
    foutPosteriorMeanPerPair.openOrExit(outFileRoot + ".perPairPosteriorMeans.gz");
  }
  if (m_writePerPairMAP && !decodingParams.FastSMC) {
    if (foutMAPPerPair) {
      foutMAPPerPair.close();
    }
    foutMAPPerPair.openOrExit(outFileRoot + ".perPairMAP.gz");
  }

  m_decodingReturnValues.sumOverPairs = Eigen::ArrayXXf::Zero(seqLen, states);

  if (decodingParams.doMajorMinorPosteriorSums) {
    m_decodingReturnValues.sumOverPairs00 = Eigen::ArrayXXf::Zero(seqLen, states);
    m_decodingReturnValues.sumOverPairs01 = Eigen::ArrayXXf::Zero(seqLen, states);
    m_decodingReturnValues.sumOverPairs11 = Eigen::ArrayXXf::Zero(seqLen, states);
  }
}

// Decodes all pairs. Returns a sum of all decoded posteriors (sequenceLength x states).
void HMM::decodeAll(int jobs, int jobInd)
{

  auto t0 = std::chrono::high_resolution_clock::now();
  Timer timer;

  // Decode whole chromosomes with the default burn-in, whatever an earlier decodeHapPairs call left behind
  std::fill(fromBatch.begin(), fromBatch.end(), 0u);
  std::fill(toBatch.begin(), toBatch.end(), static_cast<unsigned>(sequenceLength));
  mCmBurnIn = defaultCmBurnIn;
  m_fillDecodePairsResults = false;
  updateOutputStructures();

  const vector<Individual>& individuals = data.individuals;
  uint64 lastPercentage = -1;
  uint64 N = individuals.size();
  uint64 pairs = 0, pairsJob = 0;

  if (decodingParams.FastSMC) {
    // create IBD output file
    const std::string ibdFile = decodingParams.outFileRoot + "." + std::to_string(jobInd) + "." + std::to_string(jobs) +
                                (decodingParams.BIN_OUT ? ".FastSMC.bibd.gz" : ".FastSMC.ibd.gz");
    gzoutIBD = gzopen(ibdFile.c_str(), decodingParams.BIN_OUT ? "wb" : "w");
    if (gzoutIBD == nullptr) {
      throw std::runtime_error(fmt::format("Could not open FastSMC output file {}", ibdFile));
    }
    if (decodingParams.BIN_OUT) {
      writeBinaryInfoIntoFile();
    }

    if (decodingParams.hashing) {
      return;
    }
  }

  // calculate total number of pairs to decode
  uint64 totPairs;
  if (!decodingParams.withinOnly) {
    totPairs = 2 * N * N - N;
  } else {
    totPairs = N;
  }

  // figure out the range of pairs for this job number
  uint64 pairsStart = totPairs * (jobInd - 1) / jobs;
  uint64 pairsEnd = totPairs * jobInd / jobs;
  uint64 totPairsJob = pairsEnd - pairsStart;

  fmt::print("jobInd: {}   jobs: {}\n", jobInd, jobs);
  fmt::print("pairsStart: {}   pairsEnd: {}   totPairsJob: {}\n", pairsStart, pairsEnd, totPairsJob);

  // alloc
  m_observationsBatch.clear();
  for (uint i = 0; i < individuals.size(); i++) {
    if (!decodingParams.withinOnly) {
      for (uint j = 0; j < i; j++) {
        // different individuals; decode 2 haps x 2 haps
        for (int iHap = 1; iHap <= 2; iHap++) {
          for (int jHap = 1; jHap <= 2; jHap++) {
            if (pairsStart <= pairs && pairs < pairsEnd) {
              addToBatch(m_observationsBatch, makePairObs(jHap, j, iHap, i));
              pairsJob++;
            }
            pairs++;
            currPair = pairs;
          }
        }
      }
    }
    // this is the same individual; only decode across chromosomes
    if (pairsStart <= pairs && pairs < pairsEnd) {
      addToBatch(m_observationsBatch, makePairObs(1, i, 2, i));
      pairsJob++;
    }
    pairs++;
    currPair = pairs;
    // A job can have no pairs, when there are more jobs than pairs
    uint64 percentage = totPairsJob == 0 ? 100 : 100 * pairsJob / totPairsJob;
    if (percentage != lastPercentage) {
      cout << "\rDecoding progress: " << percentage << "%"
           << "  (" << pairsJob << "/" << totPairsJob << ")" << flush;
    }
    lastPercentage = percentage;
  }

  auto t1 = std::chrono::high_resolution_clock::now();
  auto ticksDecodeAll = t1 - t0;
  printf("\nDecoded %" PRIu64 " pairs in %.9f seconds.\n", pairsJob, timer.update_time());

  // print some stats
  asmc::printPctTime("forward", ticksForward / ticksDecodeAll);
  asmc::printPctTime("backward", ticksBackward / ticksDecodeAll);
  asmc::printPctTime("combine", ticksCombine / ticksDecodeAll);
  asmc::printPctTime("sumOverPairs", ticksSumOverPairs / ticksDecodeAll);
  asmc::printPctTime("outputPerPair", ticksOutputPerPair / ticksDecodeAll);
  asmc::printPctTime("other",
                     1 - (ticksForward + ticksBackward + ticksCombine + ticksSumOverPairs + ticksOutputPerPair) /
                             ticksDecodeAll);

  finishDecoding();
}

void HMM::writeBinaryInfoIntoFile()
{
  const bool outputIbdScore = !decodingParams.hashingOnly;
  gzwrite(gzoutIBD, (char*)&decodingParams.outputIbdSegmentLength, sizeof(bool));
  gzwrite(gzoutIBD, (char*)&outputIbdScore, sizeof(bool));
  gzwrite(gzoutIBD, (char*)&decodingParams.doPerPairPosteriorMean, sizeof(bool));
  gzwrite(gzoutIBD, (char*)&decodingParams.doPerPairMAP, sizeof(bool));
  gzwrite(gzoutIBD, (char*)&data.chrNumber, sizeof(int));
  unsigned int nbInd = data.individuals.size();
  unsigned int lengthFamid;
  unsigned int lengthIid;
  gzwrite(gzoutIBD, (char*)&nbInd, sizeof(unsigned int));
  for (unsigned int i = 0; i < nbInd; i++) {
    lengthFamid = data.FamIDList[i].size();
    gzwrite(gzoutIBD, (char*)&lengthFamid, sizeof(unsigned int));
    gzwrite(gzoutIBD, data.FamIDList[i].c_str(), lengthFamid);
    lengthIid = data.IIDList[i].size();
    gzwrite(gzoutIBD, (char*)&lengthIid, sizeof(unsigned int));
    gzwrite(gzoutIBD, data.IIDList[i].c_str(), lengthIid);
  }
}

void HMM::decodePairs(const vector<uint>& individualsA, const vector<uint>& individualsB)
{
  if (individualsA.size() != individualsB.size()) {
    throw runtime_error("vector of A indicies must be the same size as vector of B indicies");
  }
  for (size_t i = 0; i < individualsA.size(); ++i) {
    decodePair(individualsA[i], individualsB[i]);
  }
}

void HMM::decodePair(const uint i, const uint j)
{
  const vector<Individual>& individuals = data.individuals;
  assert(i < individuals.size());
  assert(j < individuals.size());

  if (i != j) {
    // different individuals; decode 2 haps x 2 haps
    for (int iHap = 1; iHap <= 2; iHap++) {
      for (int jHap = 1; jHap <= 2; jHap++) {
        addToBatch(m_observationsBatch, makePairObs(iHap, i, jHap, j));
      }
    }
  } else {
    // this is the same individual; only decode across chromosomes
    addToBatch(m_observationsBatch, makePairObs(1, i, 2, i));
  }
}

void HMM::decodeHapPair(const unsigned long i, const unsigned long j)
{
  auto numHaps = 2ul * data.individuals.size();
  assert(i < numHaps);
  assert(j < numHaps);

  auto [iInd, iHap] = asmc::hapToDipId(i);
  auto [jInd, jHap] = asmc::hapToDipId(j);

  addToBatch(m_observationsBatch,
             makePairObs(static_cast<int_least8_t>(iHap), iInd, static_cast<int_least8_t>(jHap), jInd));
}

void HMM::decodeHapPairs(const std::vector<unsigned long>& hapsA, const std::vector<unsigned long>& hapsB,
                         const unsigned from, unsigned to, const float cmBurnIn)
{
  const unsigned sequenceLength = static_cast<unsigned>(data.sites);

  if (to == 0u) {
    to = sequenceLength;
  }

  if (from >= to || to > sequenceLength) {
    throw std::runtime_error(
      fmt::format("Require 0 <= from < to <= sequenceLength but got 0 <= {} < {} <= {}\n", from, to, sequenceLength)
    );
  }

  if (cmBurnIn < 0.f) {
        throw std::runtime_error(fmt::format("Burn-in dist in cM should be >= 0.0 but got cmBirnIn = {}\n", cmBurnIn));
  }

  std::fill(fromBatch.begin(), fromBatch.end(), from);
  std::fill(toBatch.begin(), toBatch.end(), to);
  mCmBurnIn = cmBurnIn;

  updateOutputStructures();

  if (hapsA.size() != hapsB.size()) {
    throw std::runtime_error("vector of A indices must be the same size as vector of B indices");
  }
  for (size_t i = 0; i < hapsA.size(); ++i) {
    decodeHapPair(hapsA[i], hapsB[i]);
  }
}

void HMM::decodeHapPairsParallel(const std::vector<unsigned long>& hapsA, const std::vector<unsigned long>& hapsB,
                                  const unsigned from, unsigned to, const float cmBurnIn, int nThreads)
{
  // The parallel path produces only per-pair posterior means and MAPs, so reject anything else rather than leave it
  // empty
  if (!canDecodeCheckpointed()) {
    throw std::invalid_argument(
        "Parallel decoding produces only per-pair posterior means and MAPs. Turn off storing per-pair posteriors, "
        "storing the sum of posteriors and writing per-pair output, or use decodePairs.");
  }

  const auto numSites = static_cast<unsigned>(data.sites);
  if (to == 0u) {
    to = numSites;
  }
  if (from >= to || to > numSites) {
    throw std::runtime_error(
        fmt::format("Require 0 <= from < to <= sequenceLength but got {} < {} <= {}\n", from, to, numSites));
  }
  if (hapsA.size() != hapsB.size()) {
    throw std::runtime_error("vector of A indices must be the same size as vector of B indices");
  }

  // Record the window as decodeHapPairs does: updateOutputStructures sizes the per-pair output from it
  std::fill(fromBatch.begin(), fromBatch.end(), from);
  std::fill(toBatch.begin(), toBatch.end(), to);
  mCmBurnIn = cmBurnIn;
  updateOutputStructures();

  const DecodingWindow window{asmc::getFromPosition(data.geneticPositions, from, mCmBurnIn),
                              asmc::getToPosition(data.geneticPositions, to, mCmBurnIn), from, to};
  const std::vector<PairBatch> batches = makePairBatches(hapsA, hapsB, window);
  std::vector<BatchSummaries> summaries(batches.size());

  const unsigned decodedSites = window.decodeTo - window.decodeFrom;
  const unsigned segmentLength = checkpointSegmentLength(decodedSites);
  const unsigned numSegments = (decodedSites + segmentLength - 1) / segmentLength;

  // Batches are independent, and each thread has its own buffers. Without OpenMP the pragmas are ignored and the
  // batches are decoded in turn, with the same results. A num_threads clause, rather than omp_set_num_threads, leaves
  // the thread count of any other OpenMP code in the process unchanged (for example numpy's, when called from Python).
#pragma omp parallel num_threads(std::max(nThreads, 1))
  {
    CheckpointedDecodeBuffers buffers(sequenceLength, states, m_batchSize, numSegments, segmentLength);
#pragma omp for schedule(dynamic)
    for (long int batchIdx = 0; batchIdx < static_cast<long int>(batches.size()); ++batchIdx) {
      decodeBatchCheckpointed(batches[batchIdx], window, segmentLength, buffers, summaries[batchIdx]);
    }
  }

  storeBatchSummaries(batches, summaries);
}

bool HMM::canDecodeCheckpointed() const
{
  // Posterior sums (doPosteriorSums) do not count: decodePairs never returns them, only decodeAll does
  return !(m_storePerPairPosterior || m_storeSumOfPosterior || m_writePerPairPosteriorMean || m_writePerPairMAP ||
           decodingParams.FastSMC);
}

unsigned HMM::checkpointSegmentLength(const unsigned numSites)
{
  constexpr unsigned minSegmentLength = 256u;
  return std::max(minSegmentLength, static_cast<unsigned>(std::sqrt(static_cast<double>(numSites))));
}

HMM::CheckpointedDecodeBuffers::CheckpointedDecodeBuffers(const long int numSites, const int numStates,
                                                          const int batchSize, const unsigned numSegments,
                                                          const unsigned segmentLength)
    : obsIsZero(numSites * batchSize), obsIsTwo(numSites * batchSize),
      allZeros(Eigen::ArrayXf::Zero(numSites * batchSize)),
      checkpointAlpha(static_cast<long int>(numSegments) * numStates * batchSize),
      segmentAlpha(static_cast<long int>(segmentLength) * numStates * batchSize), beta(numStates * batchSize),
      nextBeta(numStates * batchSize), posteriorSums(batchSize), mapValue(batchSize)
{
}

std::vector<HMM::PairBatch> HMM::makePairBatches(const std::vector<unsigned long>& hapsA,
                                                 const std::vector<unsigned long>& hapsB, const DecodingWindow& window)
{
  // As in addToBatch, restrict each pair's observations to the decoded sites unless they are the whole chromosome, so
  // that fillBatchObservations can index them from window.decodeFrom
  const bool decodingPartOfChromosome = window.decodeFrom > 0u || window.decodeTo < sequenceLength;

  std::vector<PairBatch> batches;
  for (std::size_t firstPair = 0; firstPair < hapsA.size(); firstPair += m_batchSize) {
    PairBatch batch;
    batch.firstPair = firstPair;
    batch.numPairs = std::min(static_cast<std::size_t>(m_batchSize), hapsA.size() - firstPair);
    for (std::size_t pair = firstPair; pair < firstPair + batch.numPairs; ++pair) {
      const auto [indA, hapA] = asmc::hapToDipId(hapsA[pair]);
      const auto [indB, hapB] = asmc::hapToDipId(hapsB[pair]);
      PairObservations obs = makePairObs(static_cast<int_least8_t>(hapA), static_cast<unsigned>(indA),
                                         static_cast<int_least8_t>(hapB), static_cast<unsigned>(indB));
      if (decodingPartOfChromosome) {
        makeBits(obs, window.decodeFrom, window.decodeTo);
      }
      batch.pairs.push_back(std::move(obs));
    }
    // Pad to a multiple of the SIMD lane count, as runLastBatch does. The padding's results are discarded.
    while (batch.pairs.size() % asmc::getNumSimdLanes() != 0) {
      batch.pairs.push_back(batch.pairs.back());
    }
    batches.push_back(std::move(batch));
  }
  return batches;
}

void HMM::decodeBatchCheckpointed(const PairBatch& batch, const DecodingWindow& window, const unsigned segmentLength,
                                  CheckpointedDecodeBuffers& buffers, BatchSummaries& summaries)
{
  const auto batchSize = static_cast<int>(batch.pairs.size());
  const long int siteStride = static_cast<long int>(states) * batchSize;
  const long int obsLength = sequenceLength * batchSize;
  fillBatchObservations(batch.pairs, window.decodeFrom, window.decodeTo, buffers.obsIsZero.head(obsLength),
                        buffers.obsIsTwo.head(obsLength));
  const BatchObservations obs{buffers.obsIsZero.head(obsLength), buffers.obsIsTwo.head(obsLength),
                              buffers.allZeros.head(obsLength), batchSize};
  BatchStepScratch scratch(states, batchSize);

  const auto numPairs = static_cast<Eigen::Index>(batch.numPairs);
  const long int keptSites = window.keepTo - window.keepFrom;
  if (m_calculatePerPairPosteriorMean) {
    summaries.posteriorMeans.setZero(numPairs, keptSites);
  }
  if (m_calculatePerPairMAP) {
    summaries.maps.setZero(numPairs, keptSites);
  }

  forwardPassCheckpointed(obs, window, segmentLength, buffers, scratch);

  // Backward pass, segment by segment from the right. Each segment's alpha is recomputed from its checkpoint, then
  // beta is stepped back one site at a time and combined with alpha into the posterior at that site.
  // Invariant: on entering a segment other than the last, buffers.beta holds beta at the segment's end.
  const unsigned numSegments = (window.decodeTo - window.decodeFrom + segmentLength - 1) / segmentLength;
  for (unsigned segment = numSegments; segment-- > 0u;) {
    const unsigned segmentStart = window.decodeFrom + segment * segmentLength;
    const unsigned segmentEnd = std::min(segmentStart + segmentLength, window.decodeTo);
    recomputeSegmentAlpha(obs, segment, segmentStart, segmentEnd, buffers, scratch);

    for (long int pos = static_cast<long int>(segmentEnd) - 1; pos >= static_cast<long int>(segmentStart); --pos) {
      if (pos == static_cast<long int>(window.decodeTo) - 1) {
        initialBetaBatched(buffers.beta.head(siteStride), scratch);
      } else {
        // The beta just computed, at pos + 1, becomes nextBeta. Swapping exchanges pointers rather than copying.
        buffers.beta.swap(buffers.nextBeta);
        backwardStepBatched(pos, buffers.nextBeta.head(siteStride), buffers.beta.head(siteStride), obs, scratch);
      }
      if (pos >= static_cast<long int>(window.keepFrom) && pos < static_cast<long int>(window.keepTo)) {
        summarisePosteriorAtSite(buffers.segmentAlpha.segment((pos - segmentStart) * siteStride, siteStride), batchSize,
                                 batch.numPairs, pos - window.keepFrom, buffers, summaries);
      }
    }
  }
}

void HMM::forwardPassCheckpointed(const BatchObservations& obs, const DecodingWindow& window,
                                  const unsigned segmentLength, CheckpointedDecodeBuffers& buffers,
                                  BatchStepScratch& scratch)
{
  const long int siteStride = static_cast<long int>(states) * obs.batchSize;
  const unsigned numSegments = (window.decodeTo - window.decodeFrom + segmentLength - 1) / segmentLength;

  initialAlphaBatched(obs, window.decodeFrom, buffers.checkpointAlpha.head(siteStride), scratch);

  // Fill each segment but the last from its checkpoint. One more step from its last site gives the next checkpoint.
  for (unsigned segment = 0u; segment + 1u < numSegments; ++segment) {
    const unsigned segmentStart = window.decodeFrom + segment * segmentLength;
    const unsigned segmentEnd = segmentStart + segmentLength;
    recomputeSegmentAlpha(obs, segment, segmentStart, segmentEnd, buffers, scratch);
    forwardStepBatched(segmentEnd, buffers.segmentAlpha.segment((segmentLength - 1) * siteStride, siteStride),
                       buffers.checkpointAlpha.segment((segment + 1) * siteStride, siteStride), obs, scratch);
  }
}

void HMM::recomputeSegmentAlpha(const BatchObservations& obs, const unsigned segment, const unsigned segmentStart,
                                const unsigned segmentEnd, CheckpointedDecodeBuffers& buffers,
                                BatchStepScratch& scratch)
{
  const long int siteStride = static_cast<long int>(states) * obs.batchSize;
  buffers.segmentAlpha.head(siteStride) = buffers.checkpointAlpha.segment(segment * siteStride, siteStride);
  for (long int pos = segmentStart + 1; pos < segmentEnd; ++pos) {
    const long int siteInSegment = pos - segmentStart;
    forwardStepBatched(pos, buffers.segmentAlpha.segment((siteInSegment - 1) * siteStride, siteStride),
                       buffers.segmentAlpha.segment(siteInSegment * siteStride, siteStride), obs, scratch);
  }
}

void HMM::summarisePosteriorAtSite(Eigen::Ref<Eigen::ArrayXf> alpha, const int batchSize, const std::size_t numPairs,
                                   const long int offset, CheckpointedDecodeBuffers& buffers, BatchSummaries& summaries)
{
  // The kernel decodeBatch applies to all sites at once, here applied to one site, so the posterior is bit-identical
  const long int siteStride = static_cast<long int>(states) * batchSize;
  summaries.numZeroPosteriors += asmc::normalizeAlphaWithBeta(
      alpha, buffers.beta.head(siteStride), buffers.posteriorSums.head(batchSize), batchSize, states, 0, 1);

  // The same loop order as writePerPairOutput, so the sums are bit-identical too
  const auto numRealPairs = static_cast<int>(numPairs);
  if (m_calculatePerPairPosteriorMean) {
    for (int k = 0; k < states; k++) {
      for (int pair = 0; pair < numRealPairs; pair++) {
        summaries.posteriorMeans(pair, offset) += alpha[k * batchSize + pair] * expectedCoalTimes[k];
      }
    }
  }
  if (m_calculatePerPairMAP) {
    buffers.mapValue.setZero();
    for (int k = 0; k < states; k++) {
      for (int pair = 0; pair < numRealPairs; pair++) {
        const float posterior = alpha[k * batchSize + pair];
        if (buffers.mapValue[pair] < posterior) {
          summaries.maps(pair, offset) = k;
          buffers.mapValue[pair] = posterior;
        }
      }
    }
  }
}

void HMM::warnOfZeroPosteriors(const long int numZeroPosteriors)
{
  if (numZeroPosteriors > 0 && !m_warnedOfZeroPosteriors) {
    std::cerr << "Warning: at some sites a pair's posterior summed to zero (no state was possible). Those posteriors "
                 "are set to zero, so their posterior mean is 0 and their MAP state is 0.\n";
    m_warnedOfZeroPosteriors = true;
  }
}

void HMM::storeBatchSummaries(const std::vector<PairBatch>& batches, const std::vector<BatchSummaries>& summaries)
{
  for (std::size_t batchIdx = 0; batchIdx < batches.size(); ++batchIdx) {
    const PairBatch& batch = batches[batchIdx];
    warnOfZeroPosteriors(summaries[batchIdx].numZeroPosteriors);
    for (std::size_t pairInBatch = 0; pairInBatch < batch.numPairs; ++pairInBatch) {
      const PairObservations& obs = batch.pairs[pairInBatch];
      const auto outRow = static_cast<Eigen::Index>(batch.firstPair + pairInBatch);
      const auto batchRow = static_cast<Eigen::Index>(pairInBatch);

      m_decodePairsReturnStruct->perPairIndices.at(outRow) = std::make_tuple(
          asmc::dipToHapId(obs.iInd, obs.iHap), asmc::indPlusHapToCombinedId(data.IIDList.at(obs.iInd), obs.iHap),
          asmc::dipToHapId(obs.jInd, obs.jHap), asmc::indPlusHapToCombinedId(data.IIDList.at(obs.jInd), obs.jHap));
      if (m_storePerPairPosteriorMean) {
        m_decodePairsReturnStruct->perPairPosteriorMeans.row(outRow) = summaries[batchIdx].posteriorMeans.row(batchRow);
      }
      if (m_storePerPairMAP) {
        m_decodePairsReturnStruct->perPairMAPs.row(outRow) = summaries[batchIdx].maps.row(batchRow);
      }
    }
  }
}

void HMM::decodeFromHashing(const uint indivID1, const uint indivID2, const uint fromPosition, const uint toPosition)
{
  const vector<Individual>& individuals = data.individuals;

  // indivID1 & indivID2 are indices of chromosomes corresponding to individuals indivID1/2 and indivID2/2
  assert(indivID1 / 2 < individuals.size());
  assert(indivID2 / 2 < individuals.size());
  assert(fromPosition < sequenceLength);
  assert(toPosition < sequenceLength);

  Timer timerASMC;

  // ID of individual j must be smaller than ID of individual i
  unsigned int jInd = indivID1 / 2;
  unsigned int iInd = indivID2 / 2;

  PairObservations observation = makePairObs(indivID1 % 2 == 0 ? 1 : 2, jInd, indivID2 % 2 == 0 ? 1 : 2, iInd);

  // Hashing gives the last site of the match (as writePairIBD takes it), but toBatch is exclusive, as everywhere else
  nbBatch = cpt % static_cast<unsigned long>(m_batchSize);
  fromBatch[nbBatch] = fromPosition;
  toBatch[nbBatch] = std::min(toPosition + 1u, static_cast<unsigned>(sequenceLength));
  addToBatch(batchObservations, observation);
  cpt++;
  if (cpt % 10000 == 0) {
    cout << "\rnumber of decoded segments: " << cpt << "\t"
         << "\tdetected segments: " << nbSegmentsDetected << flush;
  }
  timeASMC += timerASMC.update_time();
}

uint HMM::getStateThreshold()
{
  uint result = 0u;
  const vector<float>& disc = m_decodingQuant.discretization;

  while (disc[result] < static_cast<float>(decodingParams.time) && result < m_decodingQuant.states) {
    result++;
  }
  return result;
}

void HMM::finishDecoding()
{
  runLastBatch(m_observationsBatch);
  if (m_writePerPairPosteriorMean) {
    foutPosteriorMeanPerPair.close();
  }
  if (m_writePerPairMAP) {
    foutMAPPerPair.close();
  }
}

void HMM::closeIBDFile()
{
  gzclose(gzoutIBD);
}

void HMM::finishFromHashing()
{
  if (!decodingParams.hashingOnly) {
    runLastBatch(batchObservations);
  }

  closeIBDFile();
}

// add pair to batch and run if we have enough
void HMM::addToBatch(vector<PairObservations>& obsBatch, const PairObservations& observations)
{
  obsBatch.push_back(observations);
  if (static_cast<int>(obsBatch.size()) == m_batchSize) {

    // taking the maximum 'to' position and the minimum 'from' position in the batch
    startBatch = *std::min_element(fromBatch.begin(), fromBatch.end());
    endBatch = *std::max_element(toBatch.begin(), toBatch.end());

    unsigned int from = asmc::getFromPosition(data.geneticPositions, startBatch, mCmBurnIn);
    unsigned int to = asmc::getToPosition(data.geneticPositions, endBatch, mCmBurnIn);

    const bool fastsmcWithHashing = decodingParams.FastSMC && decodingParams.hashing;
    const bool fromOrTo = from > 0u || to < sequenceLength;
    const bool makeBitsOnlyOnSubsequence = fastsmcWithHashing || fromOrTo;
    if (makeBitsOnlyOnSubsequence) {
      for (auto& obs : obsBatch) {
        makeBits(obs, from, to);
      }
    }

    // decodeBatch saves posteriors into m_alphaBuffer [sequenceLength x states x m_batchSize]
    decodeBatch(obsBatch, from, to);

    augmentSumOverPairs(obsBatch, m_batchSize, m_batchSize, from, to);
    if (needsPerPairOutput()) {
      writePerPairOutput(m_batchSize, m_batchSize, obsBatch);
    }

    if (decodingParams.FastSMC) {
      writePerPairOutputFastSMC(m_batchSize, m_batchSize, obsBatch);
    }

    // reinitializing batch variables
    startBatch = sequenceLength;
    endBatch = 0;
    obsBatch.clear();
  }
}

// complete with leftover pairs
void HMM::runLastBatch(vector<PairObservations>& obsBatch)
{
  if (obsBatch.empty()) {
    return;
  }

  auto actualBatchSize = obsBatch.size();

  // taking the maximum To position and the minimum From position in the batch
  startBatch = *std::min_element(fromBatch.begin(), fromBatch.begin() + actualBatchSize);
  endBatch = *std::max_element(toBatch.begin(), toBatch.begin() + actualBatchSize);

  unsigned int from = asmc::getFromPosition(data.geneticPositions, startBatch, mCmBurnIn);
  unsigned int to = asmc::getToPosition(data.geneticPositions, endBatch, mCmBurnIn);

  const bool fastsmcWithHashing = decodingParams.FastSMC && decodingParams.hashing;
  const bool fromOrTo = from > 0u || to < sequenceLength;
  const bool makeBitsOnlyOnSubsequence = fastsmcWithHashing || fromOrTo;
  if (makeBitsOnlyOnSubsequence) {
    for (auto& obs : obsBatch) {
      makeBits(obs, from, to);
    }
  }

  // fill to size divisible by number of SIMD lanes
  while (obsBatch.size() % asmc::getNumSimdLanes() != 0) {
    obsBatch.push_back(obsBatch.back());
  }

  auto paddedBatchSize = obsBatch.size();

  // decodeBatch saves posteriors into m_alphaBuffer [sequenceLength x states x paddedBatchSize]
  decodeBatch(obsBatch, from, to);
  augmentSumOverPairs(obsBatch, actualBatchSize, paddedBatchSize, from, to);

  if (needsPerPairOutput()) {
    writePerPairOutput(actualBatchSize, paddedBatchSize, obsBatch);
  }

  if (decodingParams.FastSMC) {
    writePerPairOutputFastSMC(actualBatchSize, paddedBatchSize, obsBatch);
  }

  obsBatch.clear();
}

// decode a batch
void HMM::decodeBatch(const vector<PairObservations>& obsBatch, const unsigned from, const unsigned to)
{
  int curBatchSize = static_cast<int>(obsBatch.size());
  asmc::validateBatchSize(curBatchSize);

  // Lazy-allocate full-table buffers on first sequential decode call
  if (m_alphaBuffer.size() == 0) {
    m_alphaBuffer.resize(sequenceLength * states * m_batchSize);
    m_betaBuffer.resize(sequenceLength * states * m_batchSize);
  }

  Eigen::ArrayXf obsIsZeroBatch(sequenceLength * curBatchSize);
  Eigen::ArrayXf obsIsTwoBatch(sequenceLength * curBatchSize);
  fillBatchObservations(obsBatch, from, to, obsIsZeroBatch, obsIsTwoBatch);

  auto t0 = std::chrono::high_resolution_clock::now();

  // run forward
  forwardBatch(obsIsZeroBatch, obsIsTwoBatch, curBatchSize, from, to);

  auto t1 = std::chrono::high_resolution_clock::now();
  ticksForward += t1 - t0;

  // run backward
  backwardBatch(obsIsZeroBatch, obsIsTwoBatch, curBatchSize, from, to);

  auto t2 = std::chrono::high_resolution_clock::now();
  ticksBackward += t2 - t1;

  // combine (alpha * beta), normalize and store
  Eigen::Map<Eigen::ArrayXf> scale(obsIsZeroBatch.data(), obsIsZeroBatch.size()); // reuse buffer but rename to be less confusing
  warnOfZeroPosteriors(
      asmc::normalizeAlphaWithBeta(m_alphaBuffer, m_betaBuffer, scale, curBatchSize, states, from, to));

  auto t3 = std::chrono::high_resolution_clock::now();
  ticksCombine += t3 - t2;
}

HMM::BatchStepScratch::BatchStepScratch(const int numStates, const int batchSize)
    : alphaC(numStates * batchSize), AU(batchSize), vec(numStates * batchSize), BU(numStates * batchSize),
      BL(batchSize), sums(batchSize), scaling(batchSize), betweenSteps(numStates * batchSize)
{
}

void HMM::initialAlphaBatched(const BatchObservations& obs, const unsigned from, Eigen::Ref<Eigen::ArrayXf> alpha,
                              BatchStepScratch& scratch)
{
  const int batchSize = obs.batchSize;
  for (int k = 0; k < states; k++) {
    for (int v = 0; v < batchSize; v++) {
      const float firstEmission = emission1AtSite[from][k] +
                                  emission0minus1AtSite[from][k] * obs.isZero[from * batchSize + v] +
                                  emission2minus0AtSite[from][k] * obs.isTwo[from * batchSize + v];
      alpha[k * batchSize + v] = m_decodingQuant.initialStateProb[k] * firstEmission;
    }
  }
  asmc::calculateScalingBatch(alpha, scratch.scaling, scratch.sums, batchSize, states);
  asmc::applyScalingBatch(alpha, scratch.scaling, batchSize, states);
}

void HMM::forwardStepBatched(const long int pos, Eigen::Ref<Eigen::ArrayXf> previousAlpha,
                             Eigen::Ref<Eigen::ArrayXf> nextAlpha, const BatchObservations& obs,
                             BatchStepScratch& scratch)
{
  const int batchSize = obs.batchSize;
  const float recDist =
      asmc::roundMorgans(data.geneticPositions[pos] - data.geneticPositions[pos - 1], precision, minGenetic);

  if (decodingParams.decodingSequence) {
    // First across the homozygous gap before the marker, then the marker itself. The intermediate result goes into
    // scratch.betweenSteps so that previousAlpha, which may be stored, is not overwritten.
    const float markerRecRate = asmc::roundMorgans(data.recRateAtMarker[pos], precision, minGenetic);
    const int gapLength =
        asmc::roundPhysical(data.physicalPositions[pos] - data.physicalPositions[pos - 1] - 1, precision);
    const float gapRecDist = asmc::roundMorgans(recDist - markerRecRate, precision, minGenetic);
    const vector<float>& homozEmission = m_decodingQuant.homozygousEmissionMap.at(gapLength);
    getNextAlphaBatched(gapRecDist, scratch.alphaC, batchSize, previousAlpha, pos, obs.allZeros, obs.allZeros,
                        scratch.AU, scratch.betweenSteps, homozEmission, homozEmission, homozEmission);
    getNextAlphaBatched(markerRecRate, scratch.alphaC, batchSize, scratch.betweenSteps, pos, obs.isZero, obs.isTwo,
                        scratch.AU, nextAlpha, emission1AtSite[pos], emission0minus1AtSite[pos],
                        emission2minus0AtSite[pos]);
  } else {
    getNextAlphaBatched(recDist, scratch.alphaC, batchSize, previousAlpha, pos, obs.isZero, obs.isTwo, scratch.AU,
                        nextAlpha, emission1AtSite[pos], emission0minus1AtSite[pos], emission2minus0AtSite[pos]);
  }

  if (pos % scalingSkip == 0) {
    asmc::calculateScalingBatch(nextAlpha, scratch.scaling, scratch.sums, batchSize, states);
    asmc::applyScalingBatch(nextAlpha, scratch.scaling, batchSize, states);
  }
}

void HMM::initialBetaBatched(Eigen::Ref<Eigen::ArrayXf> beta, BatchStepScratch& scratch)
{
  const auto batchSize = static_cast<int>(scratch.scaling.size());
  beta.setOnes();
  asmc::calculateScalingBatch(beta, scratch.scaling, scratch.sums, batchSize, states);
  asmc::applyScalingBatch(beta, scratch.scaling, batchSize, states);
}

void HMM::backwardStepBatched(const long int pos, Eigen::Ref<Eigen::ArrayXf> nextBeta, Eigen::Ref<Eigen::ArrayXf> beta,
                              const BatchObservations& obs, BatchStepScratch& scratch)
{
  const int batchSize = obs.batchSize;
  const float recDist =
      asmc::roundMorgans(data.geneticPositions[pos + 1] - data.geneticPositions[pos], precision, minGenetic);

  if (decodingParams.decodingSequence) {
    // Undo forwardStepBatched's two steps from pos to pos + 1 in reverse order: first the marker at pos + 1, then the
    // homozygous gap before it. The intermediate result goes into scratch.betweenSteps so that nextBeta, which may be
    // stored, is not overwritten.
    const float nextMarkerRecRate = asmc::roundMorgans(data.recRateAtMarker[pos + 1], precision, minGenetic);
    const int gapLength =
        asmc::roundPhysical(data.physicalPositions[pos + 1] - data.physicalPositions[pos] - 1, precision);
    const float gapRecDist = asmc::roundMorgans(recDist - nextMarkerRecRate, precision, minGenetic);
    const vector<float>& homozEmission = m_decodingQuant.homozygousEmissionMap.at(gapLength);
    getPreviousBetaBatched(nextMarkerRecRate, batchSize, nextBeta, static_cast<int>(pos), obs.isZero, obs.isTwo,
                           scratch.vec, scratch.BU, scratch.BL, scratch.betweenSteps, emission1AtSite[pos + 1],
                           emission0minus1AtSite[pos + 1], emission2minus0AtSite[pos + 1]);
    getPreviousBetaBatched(gapRecDist, batchSize, scratch.betweenSteps, static_cast<int>(pos), obs.allZeros,
                           obs.allZeros, scratch.vec, scratch.BU, scratch.BL, beta, homozEmission, homozEmission,
                           homozEmission);
  } else {
    getPreviousBetaBatched(recDist, batchSize, nextBeta, static_cast<int>(pos), obs.isZero, obs.isTwo, scratch.vec,
                           scratch.BU, scratch.BL, beta, emission1AtSite[pos + 1], emission0minus1AtSite[pos + 1],
                           emission2minus0AtSite[pos + 1]);
  }

  if (pos % scalingSkip == 0) {
    asmc::calculateScalingBatch(beta, scratch.scaling, scratch.sums, batchSize, states);
    asmc::applyScalingBatch(beta, scratch.scaling, batchSize, states);
  }
}

void HMM::forwardPassInto(Eigen::Ref<Eigen::ArrayXf> alphaBuffer, const BatchObservations& obs, const unsigned from,
                          const unsigned to)
{
  assert(obs.batchSize % asmc::getNumSimdLanes() == 0);
  const long int siteStride = static_cast<long int>(states) * obs.batchSize;
  BatchStepScratch scratch(states, obs.batchSize);

  initialAlphaBatched(obs, from, alphaBuffer.segment(from * siteStride, siteStride), scratch);
  for (long int pos = from + 1; pos < to; pos++) {
    forwardStepBatched(pos, alphaBuffer.segment((pos - 1) * siteStride, siteStride),
                       alphaBuffer.segment(pos * siteStride, siteStride), obs, scratch);
  }
}

void HMM::forwardBatch(Eigen::Ref<Eigen::ArrayXf> obsIsZeroBatch, Eigen::Ref<Eigen::ArrayXf> obsIsTwoBatch,
                       int curBatchSize, const unsigned from, const unsigned to)
{
  const BatchObservations obs{obsIsZeroBatch, obsIsTwoBatch, m_allZeros, curBatchSize};
  forwardPassInto(m_alphaBuffer, obs, from, to);
}

// compute next alpha vector in linear time
void HMM::getNextAlphaBatched(float recDistFromPrevious, Eigen::Ref<Eigen::ArrayXf> alphaC, int curBatchSize,
                              Eigen::Ref<Eigen::ArrayXf> previousAlpha, uint pos,
                              Eigen::Ref<Eigen::ArrayXf> obsIsZeroBatch, Eigen::Ref<Eigen::ArrayXf> obsIsTwoBatch,
                              Eigen::Ref<Eigen::ArrayXf> AU, Eigen::Ref<Eigen::ArrayXf> nextAlpha,
                              const std::vector<float>& emission1AtSite, const std::vector<float>& emission0minus1AtSite,
                              const std::vector<float>& emission2minus0AtSite)
{

  const float key = transitionKey(recDistFromPrevious);
  const float* B = &m_decodingQuant.Bvectors.at(key)[0];
  const float* U = &m_decodingQuant.Uvectors.at(key)[0];
  const float* D = &m_decodingQuant.Dvectors.at(key)[0];

  alphaC.segment((states - 1) * curBatchSize, curBatchSize) =
      previousAlpha.segment((states - 1) * curBatchSize, curBatchSize);

  asmc::updateAlphaColumn(alphaC, previousAlpha, curBatchSize, states);

  AU.setZero();

  asmc::updateAlphaForwardStep(nextAlpha, previousAlpha, alphaC, AU, B, U, D, m_decodingQuant.columnRatios,
                             emission1AtSite, emission0minus1AtSite, emission2minus0AtSite, obsIsZeroBatch,
                             obsIsTwoBatch, curBatchSize, states, pos);
}

void HMM::backwardPassInto(Eigen::Ref<Eigen::ArrayXf> betaBuffer, const BatchObservations& obs, const unsigned from,
                           const unsigned to)
{
  const long int siteStride = static_cast<long int>(states) * obs.batchSize;
  BatchStepScratch scratch(states, obs.batchSize);

  initialBetaBatched(betaBuffer.segment((to - 1) * siteStride, siteStride), scratch);
  for (long int pos = static_cast<long int>(to) - 2; pos >= static_cast<long int>(from); pos--) {
    backwardStepBatched(pos, betaBuffer.segment((pos + 1) * siteStride, siteStride),
                        betaBuffer.segment(pos * siteStride, siteStride), obs, scratch);
  }
}

void HMM::backwardBatch(Eigen::ArrayXf obsIsZeroBatch, Eigen::ArrayXf obsIsTwoBatch, int curBatchSize,
                        const unsigned from, const unsigned to)
{
  const BatchObservations obs{obsIsZeroBatch, obsIsTwoBatch, m_allZeros, curBatchSize};
  backwardPassInto(m_betaBuffer, obs, from, to);
}

// compute previous beta vector in linear time
void HMM::getPreviousBetaBatched(float recDistFromPrevious, int curBatchSize, Eigen::Ref<Eigen::ArrayXf> lastComputedBeta,
                                 int pos, Eigen::Ref<Eigen::ArrayXf> obsIsZeroBatch,
                                 Eigen::Ref<Eigen::ArrayXf> obsIsTwoBatch, Eigen::Ref<Eigen::ArrayXf> vec,
                                 Eigen::Ref<Eigen::ArrayXf> BU, Eigen::Ref<Eigen::ArrayXf> BL,
                                 Eigen::Ref<Eigen::ArrayXf> currentBeta, const std::vector<float>& emission1AtSite,
                                 const std::vector<float>& emission0minus1AtSite,
                                 const std::vector<float>& emission2minus0AtSite)
{
  const float key = transitionKey(recDistFromPrevious);
  const vector<float>& B = m_decodingQuant.Bvectors.at(key);
  const vector<float>& U = m_decodingQuant.Uvectors.at(key);
  const vector<float>& RR = m_decodingQuant.rowRatioVectors.at(key);
  const vector<float>& D = m_decodingQuant.Dvectors.at(key);

  asmc::computeBetaEmissionProduct(vec, lastComputedBeta, obsIsZeroBatch, obsIsTwoBatch, emission1AtSite,
                                   emission0minus1AtSite, emission2minus0AtSite, curBatchSize, states, pos);

  BU.setZero();

  asmc::computeBetaUpwardSweep(BU, vec, U, RR, curBatchSize, states);

  BL.setZero();

  asmc::computeBetaFinalCombine(currentBeta, BL, BU, vec, B, D, curBatchSize, states);
}

// --posteriorSums
void HMM::augmentSumOverPairs(vector<PairObservations>& obsBatch, int actualBatchSize, int paddedBatchSize, unsigned from, unsigned to)
{

  auto t0 = std::chrono::high_resolution_clock::now();

  if (!decodingParams.doPosteriorSums && !decodingParams.doMajorMinorPosteriorSums)
    return;

  for (long int pos = from; pos < to; pos++) {

    long int offset = pos - static_cast<long int>(from);

    for (int k = 0; k < states; k++) {
      float sum = 0;
      float sum00 = 0;
      float sum01 = 0;
      float sum11 = 0;
      for (int v = 0; v < actualBatchSize; v++) { // only loop over actual (not padding) pairs
        float posterior_pos_state_pair = m_alphaBuffer[(pos * states + k) * paddedBatchSize + v];
        if (decodingParams.doPosteriorSums) {
          sum += posterior_pos_state_pair;
        }
        if (decodingParams.doMajorMinorPosteriorSums) {
          // homMinorBits: both haplotypes carry the minor allele. obsBits: exactly one does.
          if (obsBatch.at(v).homMinorBits.at(offset)) {
            sum11 += posterior_pos_state_pair;
          } else if (obsBatch.at(v).obsBits.at(offset)) {
            sum01 += posterior_pos_state_pair;
          } else {
            sum00 += posterior_pos_state_pair;
          }
        }
      }
      if (decodingParams.doPosteriorSums) {
        m_decodingReturnValues.sumOverPairs(offset, k) += sum;
      }
      if (decodingParams.doMajorMinorPosteriorSums) {
        m_decodingReturnValues.sumOverPairs00(offset, k) += sum00;
        m_decodingReturnValues.sumOverPairs01(offset, k) += sum01;
        m_decodingReturnValues.sumOverPairs11(offset, k) += sum11;
      }
    }
  }

  auto t1 = std::chrono::high_resolution_clock::now();
  ticksSumOverPairs += t1 - t0;
}

float HMM::getPosteriorMean(const vector<float>& posterior)
{

  float normalization = 1.f / std::accumulate(posterior.begin(), posterior.end(), 0.f);

  float posteriorMean = 0.f;
  for (auto k = 0ul; k < posterior.size(); k++) {
    posteriorMean += normalization * posterior[k] * m_decodingQuant.expectedTimes[k];
  }
  return posteriorMean;
}

float HMM::getMAP(vector<float> posterior)
{
  vector<float> ratioPriorPosterior(posterior.size());
  std::transform(posterior.begin(), posterior.end(), m_decodingQuant.initialStateProb.begin(),
                 ratioPriorPosterior.begin(), std::divides<>());
  const auto MAP_location = std::distance(ratioPriorPosterior.begin(),
                                          std::max_element(ratioPriorPosterior.begin(), ratioPriorPosterior.end()));
  return m_decodingQuant.expectedTimes[MAP_location];
}

// write an IBD segment into output file
void HMM::writePairIBD(const PairObservations& obs, unsigned int posStart, unsigned int posEnd, float prob,
                       const vector<float>& posterior)
{
  nbSegmentsDetected++;
  if (!decodingParams.BIN_OUT) {

    std::stringstream record;
    record << std::setprecision(std::numeric_limits<float>::digits10 + 1);

    record << data.FamIDList[obs.iInd] << '\t' << data.IIDList[obs.iInd] << '\t' << static_cast<int>(obs.iHap) << '\t'
           << data.FamIDList[obs.jInd] << '\t' << data.IIDList[obs.jInd] << '\t' << static_cast<int>(obs.jHap) << '\t'
           << data.chrNumber;

    record << '\t' << data.physicalPositions[posStart] << '\t' << data.physicalPositions[posEnd];

    if (decodingParams.outputIbdSegmentLength) {
      const float length_cM = 100.f * (data.geneticPositions[posEnd] - data.geneticPositions[posStart]);
      record << '\t' << length_cM;
    }

    if (!decodingParams.hashingOnly) {
      const double ibd_score = prob / static_cast<double>(posEnd - posStart + 1u);
      record << '\t' << ibd_score;
    }

    if (decodingParams.doPerPairPosteriorMean) {
      record << '\t' << getPosteriorMean(posterior);
    }

    if (decodingParams.doPerPairMAP) {
      record << '\t' << getMAP(posterior);
    }

    record << '\n';

    const std::string record_str = record.str();
    gzwrite(gzoutIBD, record_str.c_str(), record_str.size());

  } else {
    unsigned int ind[2];
    ind[0] = obs.iInd;
    ind[1] = obs.jInd;
    std::uint_least8_t hap[2];
    hap[0] = obs.iHap;
    hap[1] = obs.jHap;
    int pos[2];
    pos[0] = data.physicalPositions[posStart];
    pos[1] = data.physicalPositions[posEnd];
    gzwrite(gzoutIBD, (char*)&ind[0], sizeof(unsigned int));
    gzwrite(gzoutIBD, &hap[0], sizeof(std::uint_least8_t));
    gzwrite(gzoutIBD, (char*)&ind[1], sizeof(unsigned int));
    gzwrite(gzoutIBD, &hap[1], sizeof(std::uint_least8_t));
    gzwrite(gzoutIBD, (char*)&pos[0], sizeof(int));
    gzwrite(gzoutIBD, (char*)&pos[1], sizeof(int));
    if (decodingParams.outputIbdSegmentLength) {
      const float length_cM = 100.f * (data.geneticPositions[posEnd] - data.geneticPositions[posStart]);
      gzwrite(gzoutIBD, (char*)&length_cM, sizeof(float));
    }
    if (!decodingParams.hashingOnly) {
      const auto ibd_score = static_cast<float>(prob / static_cast<double>(posEnd - posStart + 1u));
      gzwrite(gzoutIBD, (char*)&ibd_score, sizeof(float));
    }
    if (decodingParams.doPerPairPosteriorMean) {
      float postMean = getPosteriorMean(posterior);
      gzwrite(gzoutIBD, (char*)&postMean, sizeof(float));
    }
    if (decodingParams.doPerPairMAP) {
      float map = getMAP(posterior);
      gzwrite(gzoutIBD, (char*)&map, sizeof(float));
    }
  }
}

void HMM::writePerPairOutputFastSMC(int actualBatchSize, int paddedBatchSize, const vector<PairObservations>& obsBatch)
{
  for (int v = 0; v < actualBatchSize; v++) {
    bool isIBD = false, isIBD1 = false, isIBD2 = false,
         isIBD3 = false; // true if previous position is IBD, false otherwise
    unsigned int startIBD = 0, startIBD1 = 0, startIBD2 = 0, startIBD3 = 0;
    unsigned int endIBD = 0, endIBD1 = 0, endIBD2 = 0, endIBD3 = 0;
    float posteriorIBD = 0; // cumulative posterior on an IBD segment
    vector<float> posterior;
    vector<float> sum_posterior_per_state;
    vector<float> prev_sum_posterior_per_state;

    if (decodingParams.doPerPairPosteriorMean || decodingParams.doPerPairMAP) {
      for (uint k = 0; k < ageThreshold; k++) {
        posterior.push_back(0);
        sum_posterior_per_state.push_back(0);
        prev_sum_posterior_per_state.push_back(0);
      }
    }

    if (decodingParams.hashing) {
      // remove these 2 lines if you want the preprocessing step to be less permissive
      // TODO : add a flag for this option
      fromBatch[v] = startBatch;
      toBatch[v] = endBatch;
    }

    for (unsigned int pos = fromBatch[v]; pos < toBatch[v]; pos++) {
      float sum = 0;

      if (decodingParams.doPerPairPosteriorMean || decodingParams.doPerPairMAP) {
        for (uint k = 0; k < ageThreshold; k++) {
          // 64-bit index: pos * states * batch size can exceed 2^32
          float posterior_pos_state_pair =
              m_alphaBuffer[(static_cast<long int>(pos) * states + k) * paddedBatchSize + v];
          posterior[k] = posterior_pos_state_pair;
          prev_sum_posterior_per_state[k] = sum_posterior_per_state[k];
          sum_posterior_per_state[k] += posterior_pos_state_pair;
          if (k < stateThreshold) {
            sum += posterior_pos_state_pair;
          }
        }
      } else {
        for (uint k = 0; k < stateThreshold; k++) {
          float posterior_pos_state_pair =
              m_alphaBuffer[(static_cast<long int>(pos) * states + k) * paddedBatchSize + v];
          sum += posterior_pos_state_pair;
        }
      }

      if (sum >= 1000 * probabilityThreshold) {
        if (!isIBD) {
          startIBD = pos;
          sum_posterior_per_state = posterior;
          if (pos > fromBatch[v] && isIBD1) {
            endIBD1 = pos - 1;
            writePairIBD(obsBatch[v], startIBD1, endIBD1, posteriorIBD, prev_sum_posterior_per_state);
          } else if (pos > fromBatch[v] && isIBD2) {
            endIBD2 = pos - 1;
            writePairIBD(obsBatch[v], startIBD2, endIBD2, posteriorIBD, prev_sum_posterior_per_state);
          } else if (pos > fromBatch[v] && isIBD3) {
            endIBD3 = pos - 1;
            writePairIBD(obsBatch[v], startIBD3, endIBD3, posteriorIBD, prev_sum_posterior_per_state);
          }
          posteriorIBD = sum;
        } else {
          posteriorIBD += sum;
        }
        if (pos == toBatch[v] - 1) {
          endIBD = toBatch[v] - 1;
          writePairIBD(obsBatch[v], startIBD, endIBD, posteriorIBD, sum_posterior_per_state);
          posteriorIBD = 0;
        }
        isIBD = true;
        isIBD1 = false, isIBD2 = false, isIBD3 = false;
      } else if (sum >= 100 * probabilityThreshold) {
        if (!isIBD1) {
          startIBD1 = pos;
          sum_posterior_per_state = posterior;
          if (pos > fromBatch[v] && isIBD) {
            endIBD = pos - 1;
            writePairIBD(obsBatch[v], startIBD, endIBD, posteriorIBD, prev_sum_posterior_per_state);
          } else if (pos > fromBatch[v] && isIBD2) {
            endIBD2 = pos - 1;
            writePairIBD(obsBatch[v], startIBD2, endIBD2, posteriorIBD, prev_sum_posterior_per_state);
          } else if (pos > fromBatch[v] && isIBD3) {
            endIBD3 = pos - 1;
            writePairIBD(obsBatch[v], startIBD3, endIBD3, posteriorIBD, prev_sum_posterior_per_state);
          }
          posteriorIBD = sum;
        } else {
          posteriorIBD += sum;
        }
        if (pos == toBatch[v] - 1) {
          endIBD1 = toBatch[v] - 1;
          writePairIBD(obsBatch[v], startIBD1, endIBD1, posteriorIBD, sum_posterior_per_state);
          posteriorIBD = 0;
        }
        isIBD = false, isIBD2 = false, isIBD3 = false;
        isIBD1 = true;
      } else if (sum >= 10 * probabilityThreshold) {
        if (!isIBD2) {
          startIBD2 = pos;
          sum_posterior_per_state = posterior;
          if (pos > fromBatch[v] && isIBD1) {
            endIBD1 = pos - 1;
            writePairIBD(obsBatch[v], startIBD1, endIBD1, posteriorIBD, prev_sum_posterior_per_state);
          } else if (pos > fromBatch[v] && isIBD) {
            endIBD = pos - 1;
            writePairIBD(obsBatch[v], startIBD, endIBD, posteriorIBD, prev_sum_posterior_per_state);
          } else if (pos > fromBatch[v] && isIBD3) {
            endIBD3 = pos - 1;
            writePairIBD(obsBatch[v], startIBD3, endIBD3, posteriorIBD, prev_sum_posterior_per_state);
          }
          posteriorIBD = sum;
        } else {
          posteriorIBD += sum;
        }
        if (pos == toBatch[v] - 1) {
          endIBD2 = toBatch[v] - 1;
          writePairIBD(obsBatch[v], startIBD2, endIBD2, posteriorIBD, sum_posterior_per_state);
          posteriorIBD = 0;
        }
        isIBD = false, isIBD1 = false, isIBD3 = false;
        isIBD2 = true;
      } else if (sum >= probabilityThreshold) {
        if (!isIBD3) {
          startIBD3 = pos;
          sum_posterior_per_state = posterior;
          if (pos > fromBatch[v] && isIBD1) {
            endIBD1 = pos - 1;
            writePairIBD(obsBatch[v], startIBD1, endIBD1, posteriorIBD, prev_sum_posterior_per_state);
          } else if (pos > fromBatch[v] && isIBD) {
            endIBD = pos - 1;
            writePairIBD(obsBatch[v], startIBD, endIBD, posteriorIBD, prev_sum_posterior_per_state);
          } else if (pos > fromBatch[v] && isIBD2) {
            endIBD2 = pos - 1;
            writePairIBD(obsBatch[v], startIBD2, endIBD2, posteriorIBD, prev_sum_posterior_per_state);
          }
          posteriorIBD = sum;
        } else {
          posteriorIBD += sum;
        }
        if (pos == toBatch[v] - 1) {
          endIBD3 = toBatch[v] - 1;
          writePairIBD(obsBatch[v], startIBD3, endIBD3, posteriorIBD, sum_posterior_per_state);
          posteriorIBD = 0;
        }
        isIBD = false, isIBD1 = false, isIBD2 = false;
        isIBD3 = true;
      } else {
        if (isIBD) {
          endIBD = pos - 1;
          writePairIBD(obsBatch[v], startIBD, endIBD, posteriorIBD, prev_sum_posterior_per_state);
          posteriorIBD = 0;
        } else if (isIBD1) {
          endIBD1 = pos - 1;
          writePairIBD(obsBatch[v], startIBD1, endIBD1, posteriorIBD, prev_sum_posterior_per_state);
          posteriorIBD = 0;
        } else if (isIBD2) {
          endIBD2 = pos - 1;
          writePairIBD(obsBatch[v], startIBD2, endIBD2, posteriorIBD, prev_sum_posterior_per_state);
          posteriorIBD = 0;
        } else if (isIBD3) {
          endIBD3 = pos - 1;
          writePairIBD(obsBatch[v], startIBD3, endIBD3, posteriorIBD, prev_sum_posterior_per_state);
          posteriorIBD = 0;
        }
        isIBD = false, isIBD1 = false, isIBD2 = false, isIBD3 = false;
      }
    }
  }
}

bool HMM::needsPerPairOutput() const
{
  // decodePairs fills the pair indices whatever the outputs, so a struct being filled always needs writePerPairOutput
  return !decodingParams.FastSMC &&
         (m_calculatePerPairMAP || m_calculatePerPairPosteriorMean || m_fillDecodePairsResults);
}

// will eventually write binary output instead of gzipped
void HMM::writePerPairOutput(int actualBatchSize, int paddedBatchSize, const vector<PairObservations>& obsBatch)
{
  auto t0 = std::chrono::high_resolution_clock::now();

  const long int seqFrom = static_cast<long int>(*std::min_element(fromBatch.begin(), fromBatch.end()));
  const long int seqTo = static_cast<long int>(*std::max_element(toBatch.begin(), toBatch.end()));
  assert(seqTo > seqFrom);
  const unsigned seqLen = seqTo - seqFrom;

  Eigen::Array<Eigen::Array<float, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>, Eigen::Dynamic, 1> posteriors;

  // One pass over the posteriors gives the per-pair posterior means, the posteriors to store and their sum. Storing
  // posteriors implies calculating means (updateOutputStructures), but the sum can be requested on its own.
  const bool sumPosteriors = m_storeSumOfPosterior && m_fillDecodePairsResults;
  if (m_calculatePerPairPosteriorMean || sumPosteriors) {
    if (m_calculatePerPairPosteriorMean) {
      meanPost.setZero();
    }

    // Store posteriors for batch, but only if requested (large amount of data)
    if (m_storePerPairPosterior) {
      posteriors.resize(actualBatchSize);
      for (Eigen::Index batchIdx = 0ll; batchIdx < actualBatchSize; ++batchIdx) {
        posteriors(batchIdx).resize(states, seqLen);
      }
    }

    for (long int pos = seqFrom; pos < seqTo; pos++) {
      const long int offset = pos - seqFrom;
      for (int k = 0; k < states; k++) {
        for (int batchIdx = 0; batchIdx < actualBatchSize; batchIdx++) {
          float posterior_pos_state_pair = m_alphaBuffer[(pos * states + k) * paddedBatchSize + batchIdx];
          float postValue = posterior_pos_state_pair;
          if (m_calculatePerPairPosteriorMean) {
            meanPost(batchIdx, offset) += postValue * expectedCoalTimes[k];
          }
          if (m_storePerPairPosterior) {
            posteriors(batchIdx)(k, offset) = postValue;
          }
          if (sumPosteriors) {
            m_decodePairsReturnStruct->sumOfPosteriors(k, offset) += postValue;
          }
        }
      }
    }
  }

  // Calculate per pair MAP
  if (m_calculatePerPairMAP) {
    MAP.setZero();
    for (long int pos = seqFrom; pos < seqTo; pos++) {
      const long int offset = pos - seqFrom;
      currentMAPValue.setZero();
      for (int k = 0; k < states; k++) {
        for (int batchIdx = 0; batchIdx < actualBatchSize; batchIdx++) {
          float posterior_pos_state_pair = m_alphaBuffer[(pos * states + k) * paddedBatchSize + batchIdx];
          if (currentMAPValue[batchIdx] < posterior_pos_state_pair) {
            MAP(batchIdx, offset) = k;
            currentMAPValue[batchIdx] = posterior_pos_state_pair;
          }
        }
      }
    }
  }

  // Write per pair posterior mean to file
  if (m_writePerPairPosteriorMean) {
    foutPosteriorMeanPerPair << meanPost.topRows(actualBatchSize).format(m_eigenOutputFormat);
  }

  // Write per pair MAP to file
  if (m_writePerPairMAP) {
    foutMAPPerPair << MAP.topRows(actualBatchSize).format(m_eigenOutputFormat);
  }

  // Store per pair information, if decodePairs asked for it. The pair indices are stored whatever the outputs.
  if (m_fillDecodePairsResults) {
    for (int batchIdx = 0; batchIdx < actualBatchSize; ++batchIdx) {

      // Get the index: this is the row we need to write into
      const auto outIdx = static_cast<Eigen::Index>(m_decodePairsReturnStruct->getNumWritten());

      // Record the index information
      unsigned long hapA = asmc::dipToHapId(obsBatch[batchIdx].iInd, obsBatch[batchIdx].iHap);
      unsigned long hapB = asmc::dipToHapId(obsBatch[batchIdx].jInd, obsBatch[batchIdx].jHap);
      std::string indIdA =
          asmc::indPlusHapToCombinedId(data.IIDList.at(obsBatch[batchIdx].iInd), obsBatch[batchIdx].iHap);
      std::string indIdB =
          asmc::indPlusHapToCombinedId(data.IIDList.at(obsBatch[batchIdx].jInd), obsBatch[batchIdx].jHap);

      m_decodePairsReturnStruct->perPairIndices.at(outIdx) = std::make_tuple(hapA, indIdA, hapB, indIdB);

      if (m_storePerPairPosterior) {
        m_decodePairsReturnStruct->perPairPosteriors.at(outIdx) = posteriors(batchIdx);
      }

      if (m_storePerPairPosteriorMean) {
        m_decodePairsReturnStruct->perPairPosteriorMeans.row(outIdx) = meanPost.row(batchIdx);
      }

      if (m_storePerPairMAP) {
        m_decodePairsReturnStruct->perPairMAPs.row(outIdx) = MAP.row(batchIdx);
      }

      // Increment
      m_decodePairsReturnStruct->incrementNumWritten();
    }
  }

  auto t1 = std::chrono::high_resolution_clock::now();
  ticksOutputPerPair += t1 - t0;
}

// *********************************************************************
// non-batched computations (for debugging and pedagogical reasons only)
// *********************************************************************

vector<vector<float>> HMM::decode(const PairObservations& observations)
{
  return decode(observations, 0, sequenceLength);
}

vector<vector<float>> HMM::decode(const PairObservations& observations, const unsigned from, const unsigned to)
{
  if (from >= to || to > sequenceLength) {
    throw std::invalid_argument(
        fmt::format("Require 0 <= from < to <= sequenceLength but got 0 <= {} < {} <= {}", from, to, sequenceLength));
  }

  auto t0 = std::chrono::high_resolution_clock::now();
  vector<vector<float>> forwardOut = forward(observations, from, to);
  auto t1 = std::chrono::high_resolution_clock::now();
  ticksForward += t1 - t0;

  vector<vector<float>> backwardOut = backward(observations, from, to);
  auto t2 = std::chrono::high_resolution_clock::now();
  ticksBackward += t2 - t1;

  // Columns outside [from, to) are zero, so only the window can be normalised
  vector<vector<float>> posterior = asmc::elementWiseMultMatrixMatrix(forwardOut, backwardOut);
  posterior = asmc::normalizeMatrixColumns(posterior, from, to);

  auto t3 = std::chrono::high_resolution_clock::now();
  ticksCombine += t3 - t2;

  return posterior;
}

// Instead of returning a whole posterior, return the MAP and posterior mean
pair<vector<float>, vector<float>> HMM::decodeSummarize(const PairObservations& observations)
{
  vector<vector<float>> posterior = decode(observations);
  size_t num_discretizations = m_decodingQuant.expectedTimes.size();
  assert(num_discretizations == posterior.size());

  vector<float> posterior_map(posterior[0].size(), 0);
  vector<float> posterior_max_so_far(posterior[0].size(), 0);
  vector<float> posterior_mean(posterior[0].size(), 0);
  for (int i = 0; i < posterior.size(); ++i) {
    for (int j = 0; j < posterior[0].size(); ++j) {
      posterior_mean[j] += posterior[i][j] * m_decodingQuant.expectedTimes[i];
      if (posterior[i][j] > posterior_max_so_far[j]) {
        posterior_max_so_far[j] = posterior[i][j];
        posterior_map[j] = m_decodingQuant.expectedTimes[i];
      }
    }
  }
  return std::make_pair(posterior_map, posterior_mean);
}

// forward step
vector<vector<float>> HMM::forward(const PairObservations& observations, const unsigned from, const unsigned to)
{

  vector<vector<float>> alpha(states, vector<float>(sequenceLength));

  // The first site's emission from the same tables as every other site, as in initialAlphaBatched
  const float firstIsZero = !observations.obsBits[from] ? 1.0f : 0.0f;
  const float firstIsHomMinor = observations.homMinorBits[from] ? 1.0f : 0.0f;
  vector<float> emission(states);
  for (int k = 0; k < states; k++) {
    emission[k] = emission1AtSite[from][k] + emission0minus1AtSite[from][k] * firstIsZero +
                  emission2minus0AtSite[from][k] * firstIsHomMinor;
  }

  vector<float> firstAlpha = asmc::elementWiseMultVectorVector(m_decodingQuant.initialStateProb, emission);

  // cumpute scaling (sum of current alpha vector)
  float m_scalingBuffer = 1.f / asmc::getSumOfVector(firstAlpha);
  // normalize current alpha vector to 1
  firstAlpha = asmc::elementWiseMultVectorScalar(firstAlpha, m_scalingBuffer);

  asmc::fillMatrixColumn(alpha, firstAlpha, from);
  // Induction Step:
  vector<float> nextAlpha(states);
  vector<float> alphaC(states + 1);
  vector<float> previousAlpha = firstAlpha;
  float lastGeneticPos = data.geneticPositions[from];
  int lastPhysicalPos = data.physicalPositions[from];

  for (long int pos = from + 1; pos < to; pos++) {
    auto t0 = std::chrono::high_resolution_clock::now();
    // get distances and rates
    float recDistFromPrevious = asmc::roundMorgans(data.geneticPositions[pos] - lastGeneticPos, precision, minGenetic);
    float currentRecRate = asmc::roundMorgans(data.recRateAtMarker[pos], precision, minGenetic);
    // if both samples are carriers, there are two distinguished, otherwise, it's the
    // or (use previous xor). This affects the number of undistinguished for the site
    float obsIsZero = !observations.obsBits[pos] ? 1.0f : 0.0f;
    float obsIsHomMinor = observations.homMinorBits[pos] ? 1.0f : 0.0f;

    if (decodingParams.decodingSequence) {
      int physDistFromPreviousMinusOne = asmc::roundPhysical(data.physicalPositions[pos] - lastPhysicalPos - 1, precision);
      float recDistFromPreviousMinusOne =
          asmc::roundMorgans(recDistFromPrevious - currentRecRate, precision, minGenetic);
      vector<float> homozEmission = m_decodingQuant.homozygousEmissionMap.at(physDistFromPreviousMinusOne);
      getNextAlpha(recDistFromPreviousMinusOne, alphaC, previousAlpha, nextAlpha, homozEmission, homozEmission,
                   homozEmission, 0.0f, 0.0f);
      previousAlpha = nextAlpha;
      getNextAlpha(currentRecRate, alphaC, previousAlpha, nextAlpha, emission1AtSite[pos], emission0minus1AtSite[pos],
                   emission2minus0AtSite[pos], obsIsZero, obsIsHomMinor);
    } else {
      getNextAlpha(recDistFromPrevious, alphaC, previousAlpha, nextAlpha, emission1AtSite[pos],
                   emission0minus1AtSite[pos], emission2minus0AtSite[pos], obsIsZero, obsIsHomMinor);
    }
    auto t1 = std::chrono::high_resolution_clock::now();
    if (pos % scalingSkip == 0) {
      // compute scaling (sum of current alpha vector)
      m_scalingBuffer = 1.f / asmc::getSumOfVector(nextAlpha);
      // normalize current alpha vector to 1
      nextAlpha = asmc::elementWiseMultVectorScalar(nextAlpha, m_scalingBuffer);
    }
    asmc::fillMatrixColumn(alpha, nextAlpha, pos);
    previousAlpha = nextAlpha;
    auto t2 = std::chrono::high_resolution_clock::now();
    t1sum += t1 - t0;
    t2sum += t2 - t1;
    // update distances
    lastGeneticPos = data.geneticPositions[pos];
    lastPhysicalPos = data.physicalPositions[pos];
  }
  return alpha;
}

void HMM::getNextAlpha(float recDistFromPrevious, vector<float>& alphaC, vector<float>& previousAlpha,
                       vector<float>& nextAlpha, vector<float>& emission1AtSite, vector<float>& emission0minus1AtSite,
                       vector<float>& emission2minus0AtSite, float obsIsZero, float obsIsHomMinor)
{
  alphaC[m_decodingQuant.states - 1] = previousAlpha[m_decodingQuant.states - 1];
  for (int k = m_decodingQuant.states - 2; k >= 0; k--) {
    alphaC[k] = alphaC[k + 1] + previousAlpha[k];
  }
  const float key = transitionKey(recDistFromPrevious);
  const float* B = &m_decodingQuant.Bvectors.at(key)[0];
  const float* U = &m_decodingQuant.Uvectors.at(key)[0];
  const float* D = &m_decodingQuant.Dvectors.at(key)[0];
  float AUc = 0;
  for (uint k = 0; k < m_decodingQuant.states; k++) {
    if (k)
      AUc = U[k - 1] * previousAlpha[k - 1] + m_decodingQuant.columnRatios[k - 1] * AUc;
    float term = AUc + D[k] * previousAlpha[k];
    if (k < m_decodingQuant.states - 1)
      term += B[k] * alphaC[k + 1];
    float currentEmission_k =
        emission1AtSite[k] + emission0minus1AtSite[k] * obsIsZero + emission2minus0AtSite[k] * obsIsHomMinor;
    nextAlpha[k] = currentEmission_k * term;
  }
}

// backward step
vector<vector<float>> HMM::backward(const PairObservations& observations, const unsigned from, const unsigned to)
{
  vector<vector<float>> beta(states, vector<float>(sequenceLength));

  vector<float> lastBeta(states);
  for (uint i = 0; i < lastBeta.size(); i++) {
    lastBeta[i] = 1.f;
  }
  // normalize current alpha vector to 1
  float m_scalingBuffer = 1.f / asmc::getSumOfVector(lastBeta);
  lastBeta = asmc::elementWiseMultVectorScalar(lastBeta, m_scalingBuffer);
  asmc::fillMatrixColumn(beta, lastBeta, to - 1);
  // Induction Step:
  vector<float> currentBeta(states);
  vector<float> BL(states);
  vector<float> BU(states);
  vector<float> lastComputedBeta = lastBeta;
  float lastGeneticPos = data.geneticPositions[to - 1];
  int lastPhysicalPos = data.physicalPositions[to - 1];

  // to - 2 is signed: with a one-site window the loop must not run, and unsigned to - 2 would wrap
  for (long int pos = static_cast<long int>(to) - 2; pos >= static_cast<long int>(from); pos--) {
    // get distances and rates
    float recDistFromPrevious = asmc::roundMorgans(lastGeneticPos - data.geneticPositions[pos], precision, minGenetic);
    // if both samples are carriers, there are two distinguished, otherwise, it's the
    // or (use previous xor). This affects the number of undistinguished for the site
    float obsIsZero = !observations.obsBits[pos + 1] ? 1.0f : 0.0f;
    float obsIsHomMinor = observations.homMinorBits[pos + 1] ? 1.0f : 0.0f;
    if (decodingParams.decodingSequence) {
      // Undo HMM::forward's two steps from pos to pos + 1 in reverse order: first the marker at pos + 1, then the
      // homozygous gap before it.
      const float nextMarkerRecRate = asmc::roundMorgans(data.recRateAtMarker[pos + 1], precision, minGenetic);
      int physDistFromPreviousMinusOne =
          asmc::roundPhysical(lastPhysicalPos - data.physicalPositions[pos] - 1, precision);
      float recDistFromPreviousMinusOne =
          asmc::roundMorgans(recDistFromPrevious - nextMarkerRecRate, precision, minGenetic);
      vector<float> homozEmission = m_decodingQuant.homozygousEmissionMap.at(physDistFromPreviousMinusOne);
      getPreviousBeta(nextMarkerRecRate, lastComputedBeta, BL, BU, currentBeta, emission1AtSite[pos + 1],
                      emission0minus1AtSite[pos + 1], emission2minus0AtSite[pos + 1], obsIsZero, obsIsHomMinor);
      lastComputedBeta = currentBeta;
      getPreviousBeta(recDistFromPreviousMinusOne, lastComputedBeta, BL, BU, currentBeta, homozEmission, homozEmission,
                      homozEmission, 0.0f, 0.0f);
    } else {
      getPreviousBeta(recDistFromPrevious, lastComputedBeta, BL, BU, currentBeta, emission1AtSite[pos + 1],
                      emission0minus1AtSite[pos + 1], emission2minus0AtSite[pos + 1], obsIsZero, obsIsHomMinor);
    }
    if (pos % scalingSkip == 0) {
      m_scalingBuffer = 1.f / asmc::getSumOfVector(currentBeta);
      currentBeta = asmc::elementWiseMultVectorScalar(currentBeta, m_scalingBuffer);
    }
    asmc::fillMatrixColumn(beta, currentBeta, pos);
    lastComputedBeta = currentBeta;
    // update distances
    lastGeneticPos = data.geneticPositions[pos];
    lastPhysicalPos = data.physicalPositions[pos];
  }
  return beta;
}

void HMM::getPreviousBeta(float recDistFromPrevious, vector<float>& lastComputedBeta, vector<float>& BL,
                          vector<float>& BU, vector<float>& currentBeta, vector<float>& emission1AtSite,
                          vector<float>& emission0minus1AtSite, vector<float>& emission2minus0AtSite, float obsIsZero,
                          float obsIsHomMinor)
{
  vector<float> vec = vector<float>(states);
  for (int k = 0; k < states; k++) {
    float currentEmission_k =
        emission1AtSite[k] + emission0minus1AtSite[k] * obsIsZero + emission2minus0AtSite[k] * obsIsHomMinor;
    vec[k] = lastComputedBeta[k] * currentEmission_k;
  }
  // compute below table
  const float key = transitionKey(recDistFromPrevious);
  float sum = 0;
  const vector<float>& B = m_decodingQuant.Bvectors.at(key);
  for (int k = 1; k < states; k++) {
    sum += B[k - 1] * vec[k - 1];
    BL[k] = sum;
  }
  // compute above table
  const vector<float>& U = m_decodingQuant.Uvectors.at(key);
  const vector<float>& RR = m_decodingQuant.rowRatioVectors.at(key);
  for (int k = states - 2; k >= 0; k--) {
    BU[k] = vec[k + 1] * U[k] + RR[k] * BU[k + 1];
  }
  // put them together
  const vector<float>& D = m_decodingQuant.Dvectors.at(key);
  for (int k = 0; k < states; k++) {
    currentBeta[k] = BL[k] + vec[k] * D[k] + BU[k];
  }
}

const DecodingQuantities& HMM::getDecodingQuantities() const
{
  return m_decodingQuant;
}

DecodePairsReturnStruct& HMM::getDecodePairsReturnStruct()
{
  return *m_decodePairsReturnStruct;
}

std::shared_ptr<DecodePairsReturnStruct> HMM::shareDecodePairsReturnStruct()
{
  return m_decodePairsReturnStruct;
}

void HMM::startDecodePairsResults(const std::vector<unsigned long>& hapIndicesA,
                                  const std::vector<unsigned long>& hapIndicesB, const long int numSites)
{
  m_decodePairsReturnStruct = std::make_shared<DecodePairsReturnStruct>();
  m_decodePairsReturnStruct->initialise(hapIndicesA, hapIndicesB, numSites, m_decodingQuant.states,
                                        m_storePerPairPosterior, m_storeSumOfPosterior, m_storePerPairPosteriorMean,
                                        m_storePerPairMAP);
  m_fillDecodePairsResults = true;
}

void HMM::updateOutputStructures() {
  m_calculatePerPairPosteriorMean =
      m_storePerPairPosteriorMean || m_writePerPairPosteriorMean || m_storePerPairPosterior;
  m_calculatePerPairMAP = m_storePerPairMAP || m_writePerPairMAP;

  const long int seqFrom = static_cast<long int>(*std::min_element(fromBatch.begin(), fromBatch.end()));
  const long int seqTo = static_cast<long int>(*std::max_element(toBatch.begin(), toBatch.end()));
  const unsigned seqLen = seqTo - seqFrom;

  if (m_calculatePerPairPosteriorMean) {
    meanPost.resize(m_batchSize, seqLen);

    if (expectedCoalTimes.empty() && !decodingParams.FastSMC) {
      if (!expectedCoalTimesFile.empty() && std::filesystem::is_regular_file(expectedCoalTimesFile)) {
        fmt::print("Reading expected coalescent times from {}\n", expectedCoalTimesFile);
        expectedCoalTimes = readExpectedTimesFromIntervalsFile(expectedCoalTimesFile.c_str());
        // The posterior mean reads one expected time per state
        if (expectedCoalTimes.size() != static_cast<std::size_t>(states)) {
          const std::size_t numTimes = expectedCoalTimes.size();
          expectedCoalTimes.clear();
          throw std::invalid_argument(fmt::format("{} has {} intervals, but the decoding quantities have {} states",
                                                  expectedCoalTimesFile, numTimes, states));
        }
      } else {
        fmt::print("Using expected coalescent times from {}\n", decodingParams.decodingQuantFile);
        expectedCoalTimes = m_decodingQuant.expectedTimes;
      }
    }
  }

  if (m_calculatePerPairMAP) {
    MAP.resize(m_batchSize, seqLen);
    currentMAPValue.resize(m_batchSize);
  }

  resetDecoding();
}

void HMM::setStorePerPairPosteriorMean(bool storePerPairPosteriorMean)
{
  m_storePerPairPosteriorMean = storePerPairPosteriorMean;
  updateOutputStructures();
}

void HMM::setWritePerPairPosteriorMean(bool writePerPairPosteriorMean)
{
  m_writePerPairPosteriorMean = writePerPairPosteriorMean;
  updateOutputStructures();
}

void HMM::setStorePerPairMap(bool storePerPairMAP)
{
  m_storePerPairMAP = storePerPairMAP;
  updateOutputStructures();
}

void HMM::setWritePerPairMap(bool writePerPairMAP)
{
  m_writePerPairMAP = writePerPairMAP;
  updateOutputStructures();
}

void HMM::setStorePerPairPosterior(bool storePerPairPosterior)
{
  m_storePerPairPosterior = storePerPairPosterior;
  updateOutputStructures();
}

void HMM::setStoreSumOfPosterior(bool storeSumOfPosterior)
{
  m_storeSumOfPosterior = storeSumOfPosterior;
  updateOutputStructures();
}
bool HMM::getStorePerPairPosteriorMean() const
{
  return m_storePerPairPosteriorMean;
}
bool HMM::getWritePerPairPosteriorMean() const
{
  return m_writePerPairPosteriorMean;
}
bool HMM::getStorePerPairMap() const
{
  return m_storePerPairMAP;
}
bool HMM::getWritePerPairMap() const
{
  return m_writePerPairMAP;
}
bool HMM::getStorePerPairPosterior() const
{
  return m_storePerPairPosterior;
}
bool HMM::getStoreSumOfPosterior() const
{
  return m_storeSumOfPosterior;
}
const DecodingParams& HMM::getDecodingParams() const
{
  return decodingParams;
}

void HMM::loadSubsetGenotypes(const int8_t* haplotypes, int numSubsetHaps)
{
  data.loadSubsetGenotypes(haplotypes, numSubsetHaps);
}

void HMM::clearGenotypes()
{
  data.clearGenotypes();
}
