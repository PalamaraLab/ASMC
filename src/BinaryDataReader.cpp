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

#include "BinaryDataReader.hpp"

#include <fmt/format.h>

#include <filesystem>
#include <stdexcept>
#include <string>
#include <utility>

namespace fs = std::filesystem;

BinaryDataReader::BinaryDataReader(const std::string& binaryFile)
{
  if (!fs::is_regular_file(binaryFile)) {
    throw std::runtime_error(fmt::format("Provided path to binary file {} is not a file\n", binaryFile));
  }

  mGzBinaryFileHandle = gzopen(binaryFile.c_str(), "rb");
  if (mGzBinaryFileHandle == nullptr) {
    throw std::runtime_error(fmt::format("Could not open binary file {}\n", binaryFile));
  }
  try {
    ReadHeader();
    CheckIfNextLineExists();
  } catch (...) {
    // The destructor does not run when the constructor throws
    gzclose(mGzBinaryFileHandle);
    throw;
  }
}

BinaryDataReader::~BinaryDataReader()
{
  gzclose(mGzBinaryFileHandle);
}

int BinaryDataReader::ReadBytes(void* destination, const unsigned numBytes)
{
  const int bytesRead = gzread(mGzBinaryFileHandle, destination, numBytes);
  if (bytesRead < 0) {
    int errorCode = Z_OK;
    throw std::runtime_error(fmt::format("Error reading binary file: {}\n", gzerror(mGzBinaryFileHandle, &errorCode)));
  }
  return bytesRead;
}

void BinaryDataReader::ReadExactly(void* destination, const unsigned numBytes, const char* what)
{
  if (ReadBytes(destination, numBytes) != static_cast<int>(numBytes)) {
    throw std::runtime_error(fmt::format("Binary file is truncated: it ends while reading {}\n", what));
  }
}

void BinaryDataReader::ReadHeader()
{
  ReadExactly(&mContainsIbdSegmentLengths, sizeof(bool), "the header");
  ReadExactly(&mContainsIbdScore, sizeof(bool), "the header");
  ReadExactly(&mContainsPosteriorAgeEstimates, sizeof(bool), "the header");
  ReadExactly(&mContainsMapAgeEstimates, sizeof(bool), "the header");
  ReadExactly(&mChromosomeNumber, sizeof(int), "the header");

  ReadExactly(&mNumIds, sizeof(unsigned), "the header");

  for (unsigned i = 0; i < mNumIds; i++) {
    unsigned lengthFamId = {};
    ReadExactly(&lengthFamId, sizeof(unsigned), "the sample IDs");
    std::string famId(lengthFamId, 'z');
    ReadExactly(famId.data(), lengthFamId, "the sample IDs");
    mFamIds.push_back(std::move(famId));

    unsigned lengthIId = {};
    ReadExactly(&lengthIId, sizeof(unsigned), "the sample IDs");
    std::string iid(lengthIId, 'z');
    ReadExactly(iid.data(), lengthIId, "the sample IDs");
    mIIds.push_back(std::move(iid));
  }
}

void BinaryDataReader::CheckIfNextLineExists()
{
  // The file may end only between records
  const int bytesRead = ReadBytes(&mPreReadStartOfNextLine, sizeof(unsigned));
  if (bytesRead == 0) {
    mMoreLinesInFile = false;
  } else if (bytesRead != static_cast<int>(sizeof(unsigned))) {
    throw std::runtime_error("Binary file is truncated: it ends while reading an IBD segment\n");
  }
}

IbdPairDataLine BinaryDataReader::getNextLine()
{
  if (!mMoreLinesInFile) {
    throw std::out_of_range("No more IBD segments in the binary file\n");
  }

  IbdPairDataLine line;

  // We have already read the first number from this line with a call to CheckIfNextLineExists()
  unsigned ind1 = mPreReadStartOfNextLine;
  unsigned ind2 = -1;

  std::uint_least8_t hap1;
  std::uint_least8_t hap2;

  const char* const segment = "an IBD segment";
  ReadExactly(&hap1, sizeof(std::uint_least8_t), segment);
  ReadExactly(&ind2, sizeof(unsigned), segment);
  ReadExactly(&hap2, sizeof(std::uint_least8_t), segment);
  ReadExactly(&line.ibdStart, sizeof(int), segment);
  ReadExactly(&line.ibdEnd, sizeof(int), segment);

  if (mContainsIbdSegmentLengths) {
    ReadExactly(&line.lengthInCentimorgans, sizeof(float), segment);
  }

  if (mContainsIbdScore) {
    ReadExactly(&line.ibdScore, sizeof(float), segment);
  }

  if (mContainsPosteriorAgeEstimates) {
    ReadExactly(&line.postEst, sizeof(float), segment);
  }

  if (mContainsMapAgeEstimates) {
    ReadExactly(&line.mapEst, sizeof(float), segment);
  }

  line.ind1Hap = static_cast<int>(hap1);
  line.ind2Hap = static_cast<int>(hap2);

  line.chromosome = mChromosomeNumber;

  line.ind1FamId = mFamIds.at(ind1);
  line.ind1Id = mIIds.at(ind1);

  line.ind2FamId = mFamIds.at(ind2);
  line.ind2Id = mIIds.at(ind2);

  // Pre-read first number from next line to check whether the line exists
  CheckIfNextLineExists();

  return line;
}

bool BinaryDataReader::moreLinesInFile() const
{
  return mMoreLinesInFile;
}
