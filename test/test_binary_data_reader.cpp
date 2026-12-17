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

#include "BinaryDataReader.hpp"
#include "test_fixtures.hpp"

#include <zlib.h>

#include <stdexcept>
#include <string>

using Catch::Approx;

namespace
{

/// The uncompressed contents of a gzipped file
std::string readUncompressed(const std::string& path)
{
  gzFile file = gzopen(path.c_str(), "rb");
  REQUIRE(file != nullptr);
  std::string contents;
  char buffer[4096];
  int bytesRead = 0;
  while ((bytesRead = gzread(file, buffer, sizeof(buffer))) > 0) {
    contents.append(buffer, static_cast<std::size_t>(bytesRead));
  }
  gzclose(file);
  return contents;
}

void writeCompressed(const std::string& path, const std::string& contents)
{
  gzFile file = gzopen(path.c_str(), "wb");
  REQUIRE(file != nullptr);
  REQUIRE(gzwrite(file, contents.data(), static_cast<unsigned>(contents.size())) == static_cast<int>(contents.size()));
  gzclose(file);
}

void readAllLines(BinaryDataReader& reader)
{
  while (reader.moreLinesInFile()) {
    reader.getNextLine();
  }
}

} // namespace

TEST_CASE("BinaryDataReader rejects truncated files", "[BinaryDataReader]")
{
  const std::string realFile = ASMC_DATA_DIR "/testing/fastsmc/binary_output.bibd.gz";
  const std::string contents = readUncompressed(realFile);
  const asmc::test::TempDirectory temp;
  const std::string truncatedFile = temp.file("truncated.bibd.gz").string();

  SECTION("in the header")
  {
    writeCompressed(truncatedFile, contents.substr(0, 6));
    REQUIRE_THROWS_AS(BinaryDataReader(truncatedFile), std::runtime_error);
  }

  SECTION("in the last segment")
  {
    writeCompressed(truncatedFile, contents.substr(0, contents.size() - 2));
    BinaryDataReader reader(truncatedFile);
    REQUIRE_THROWS_AS(readAllLines(reader), std::runtime_error);
  }

  SECTION("reading past the last segment throws")
  {
    BinaryDataReader reader(realFile);
    readAllLines(reader);
    REQUIRE_THROWS_AS(reader.getNextLine(), std::out_of_range);
  }
}

TEST_CASE("IbdPairDataLine default member test", "[BinaryDataReader]")
{
  IbdPairDataLine line;

  REQUIRE(line.ind1FamId == "0_00");
  REQUIRE(line.ind1Id == "0_00");
  REQUIRE(line.ind1Hap == -1);
  REQUIRE(line.ind2FamId == "0_00");
  REQUIRE(line.ind2Id == "0_00");
  REQUIRE(line.ind2Hap == -1);
  REQUIRE(line.chromosome == -1);
  REQUIRE(line.ibdStart == -1);
  REQUIRE(line.ibdEnd == -1);
  REQUIRE(line.lengthInCentimorgans == -1.f);
  REQUIRE(line.ibdScore == -1.f);
  REQUIRE(line.postEst == -1.f);
  REQUIRE(line.mapEst == -1.f);

  REQUIRE(line.toString() == "0_00\t0_00\t-1\t0_00\t0_00\t-1\t-1\t-1\t-1");

  line.ibdScore = 0.1;
  line.lengthInCentimorgans = 1.2;
  line.postEst = 2.3;
  line.mapEst = 3.4;

  REQUIRE(line.toString() == "0_00\t0_00\t-1\t0_00\t0_00\t-1\t-1\t-1\t-1\t1.2\t0.1\t2.3\t3.4");
}

TEST_CASE("BinaryDataReader real data test with decoding", "[BinaryDataReader]")
{
  BinaryDataReader dataReader(ASMC_DATA_DIR "/testing/fastsmc/binary_output.bibd.gz");

  IbdPairDataLine line1 = dataReader.getNextLine();
  REQUIRE(line1.ind1FamId == "1_94");
  REQUIRE(line1.ind1Id == "1_94");
  REQUIRE(line1.ind1Hap == 1);
  REQUIRE(line1.ind2FamId == "1_104");
  REQUIRE(line1.ind2Id == "1_104");
  REQUIRE(line1.ind2Hap == 1);
  REQUIRE(line1.chromosome == 1);
  REQUIRE(line1.ibdStart == 8740);
  REQUIRE(line1.ibdEnd == 1660011);
  REQUIRE(line1.lengthInCentimorgans == Approx(1.86962f).epsilon(1e-5));
  REQUIRE(line1.ibdScore == Approx(0.5073708f).epsilon(1e-5));
  REQUIRE(line1.postEst == Approx(215.6709f).epsilon(1e-5));
  REQUIRE(line1.mapEst == Approx(24.99997f).epsilon(1e-5));

  IbdPairDataLine line2 = dataReader.getNextLine();
  REQUIRE(line2.ind1FamId == "1_94");
  REQUIRE(line2.ind1Id == "1_94");
  REQUIRE(line2.ind1Hap == 1);
  REQUIRE(line2.ind2FamId == "1_104");
  REQUIRE(line2.ind2Id == "1_104");
  REQUIRE(line2.ind2Hap == 1);
  REQUIRE(line2.chromosome == 1);
  REQUIRE(line2.ibdStart == 1679626);
  REQUIRE(line2.ibdEnd == 1679626);
  REQUIRE(line2.lengthInCentimorgans == Approx(0.f).epsilon(1e-5));
  REQUIRE(line2.ibdScore == Approx(0.02249517f).epsilon(1e-5));
  REQUIRE(line2.postEst == Approx(25544.65f).epsilon(1e-5));
  REQUIRE(line2.mapEst == Approx(24.99997f).epsilon(1e-5));

  int numLinesRead = 2;
  while (dataReader.moreLinesInFile()) {
    IbdPairDataLine line = dataReader.getNextLine();
    numLinesRead++;
  }

  REQUIRE(numLinesRead == 1574);
}

TEST_CASE("BinaryDataReader real data test with only hashing", "[BinaryDataReader]")
{
  BinaryDataReader dataReader(ASMC_DATA_DIR "/testing/fastsmc/binary_output_hashing.bibd.gz");

  dataReader.getNextLine();
  dataReader.getNextLine();
  dataReader.getNextLine();
  dataReader.getNextLine();

  IbdPairDataLine line5 = dataReader.getNextLine();
  REQUIRE(line5.ind1FamId == "1_35");
  REQUIRE(line5.ind1Id == "1_35");
  REQUIRE(line5.ind1Hap == 1);
  REQUIRE(line5.ind2FamId == "1_99");
  REQUIRE(line5.ind2Id == "1_99");
  REQUIRE(line5.ind2Hap == 2);
  REQUIRE(line5.chromosome == 1);
  REQUIRE(line5.ibdStart == 8740);
  REQUIRE(line5.ibdEnd == 1572363);
  REQUIRE(line5.lengthInCentimorgans == -1.f);  // default value when not in file
  REQUIRE(line5.ibdScore == -1.f);  // default value when not in file
  REQUIRE(line5.postEst == -1.f);  // default value when not in file
  REQUIRE(line5.mapEst == -1.f);  // default value when not in file

  int numLinesRead = 5;
  while (dataReader.moreLinesInFile()) {
    IbdPairDataLine line = dataReader.getNextLine();
    numLinesRead++;
  }

  REQUIRE(numLinesRead == 495);
}
