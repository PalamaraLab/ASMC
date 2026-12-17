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

#include "IbdSegments.hpp"

#include <algorithm>

namespace asmc
{

int ibdClass(const float ibdProbability, const float probabilityThreshold)
{
  // Most confident first: the comparisons are made in this order, as FastSMC always has
  if (ibdProbability >= 1000 * probabilityThreshold) {
    return 0;
  }
  if (ibdProbability >= 100 * probabilityThreshold) {
    return 1;
  }
  if (ibdProbability >= 10 * probabilityThreshold) {
    return 2;
  }
  if (ibdProbability >= probabilityThreshold) {
    return 3;
  }
  return noIbdClass;
}

float readSitePosterior(const Eigen::ArrayXf& posteriors, const long int site, const int numStates, const int batchSize,
                        const int pair, const unsigned ibdStates, std::vector<float>& sitePosterior)
{
  // One pass over the states, because consecutive states are batchSize floats apart and so rarely share a cache line
  const std::size_t numToRead = std::max<std::size_t>(ibdStates, sitePosterior.size());
  float ibdProbability = 0.f;
  for (std::size_t state = 0; state < numToRead; ++state) {
    const float value = posteriors[(site * numStates + static_cast<long int>(state)) * batchSize + pair];
    if (state < sitePosterior.size()) {
      sitePosterior[state] = value;
    }
    if (state < ibdStates) {
      ibdProbability += value;
    }
  }
  return ibdProbability;
}

} // namespace asmc
