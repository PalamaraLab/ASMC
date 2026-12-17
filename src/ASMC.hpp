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

#ifndef ASMC_HPP
#define ASMC_HPP

#include "Data.hpp"
#include "DecodePairsReturnStruct.hpp"
#include "DecodingParams.hpp"
#include "HMM.hpp"

#include <memory>
#include <string>
#include <vector>

namespace ASMC
{

class ASMC
{

private:
  DecodingParams mParams;

  // Owns the only copy of the data. ASMC reads it through data(), so that genotypes loaded with loadSubsetGenotypes
  // are seen everywhere.
  HMM mHmm;

  const Data& data() const
  {
    return mHmm.getData();
  }

public:
  /**
   * ASMC constructor with full control over parameters, by manually specifying a DecodingParams object.
   *
   * @param params the decoding parameters
   */
  explicit ASMC(DecodingParams params);

  /**
   * ASMC constructor from a pre-built Data object, bypassing file I/O.
   *
   * @param params the decoding parameters (only decodingQuantFile and mode flags are used)
   * @param data the pre-built Data object
   */
  ASMC(DecodingParams params, Data data);

  /**
   * ASMC constructor that will set sensible defaults. If you wish to fine-tune parameters, use the constructor that
   * takes a DecodingParams object, which you can configure manually.
   *
   * @param inFileRoot the input file root
   * @param decodingQuantFile the decoding quantities file
   * @param outFileRoot the output file root, default to the input file root
   * @param decodingMode "array" or "sequence"
   * @throws std::invalid_argument if outFileRoot is "array" or "sequence", which is almost certainly a decoding mode
   * passed in the wrong place
   */
  ASMC(const std::string& inFileRoot, const std::string& decodingQuantFile, const std::string& outFileRoot = "",
       const std::string& decodingMode = "array");

  DecodingParams getDecodingParams();

  unsigned long getDiploidSampleSize();

  unsigned long getHaploidSampleSize();

  int getNumSites();

  std::vector<int> getPhysicalPositions();

  std::vector<float> getGeneticPositions();

  DecodingReturnValues decodeAllInJob();

  void decodePairs(unsigned from = 0u, unsigned to = 0u, float cmBurnIn = 0.5f);

  void decodePairs(const std::vector<unsigned long> &hapIndicesA, const std::vector<unsigned long> &hapIndicesB,
                   unsigned from = 0u, unsigned to = 0u, float cmBurnIn = 0.5f);

  void decodePairsParallel(const std::vector<unsigned long> &hapIndicesA, const std::vector<unsigned long> &hapIndicesB,
                           unsigned from = 0u, unsigned to = 0u, float cmBurnIn = 0.5f, int nThreads = 4);

  void decodePairs(const std::vector<std::string>& hapIdsA, const std::vector<std::string>& hapIdsB,
                   unsigned from = 0u, unsigned to = 0u, float cmBurnIn = 0.5f);

  DecodePairsReturnStruct getCopyOfResults();

  /// The results of the last decode. The reference is to that decode's results, which the next decode releases.
  const DecodePairsReturnStruct& getRefOfResults();

  /// Share ownership of the last decode's results, which stay valid and unchanged after later decodes
  std::shared_ptr<DecodePairsReturnStruct> shareResults();

  const std::vector<float>& getExpectedTimes();

  /// Set to true to store per pair posterior mean
  void setStorePerPairPosteriorMean(bool storePerPairPosteriorMean = true);

  /// Set to true to write per pair posterior mean to file
  void setWritePerPairPosteriorMean(bool writePerPairPosteriorMean = true);

  /// Set to true to store per pair MAP
  void setStorePerPairMap(bool storePerPairMAP = true);

  /// Set to true to write per pair MAP to file
  void setWritePerPairMap(bool writePerPairMAP = true);

  /// Set to true to store per pair posterior
  void setStorePerPairPosterior(bool storePerPairPosterior = true);

  /// Set to true to store the sum of posteriors
  void setStoreSumOfPosterior(bool storeSumOfPosterior = true);

  /// Load subset genotypes for streaming pair decoding
  void loadSubsetGenotypes(const int8_t* haplotypes, int numSubsetHaps);

  /// Clear loaded genotypes to free memory between batches
  void clearGenotypes();

};
} // namespace ASMC

#endif
