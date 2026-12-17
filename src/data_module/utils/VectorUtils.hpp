// This file is part of https://github.com/PalamaraLab/DataModule which is released under the GPL-3.0 license.
// See accompanying LICENSE and COPYING for copyright notice and full details.

#ifndef DATA_MODULE_VECTOR_UTILS_HPP
#define DATA_MODULE_VECTOR_UTILS_HPP

#include <algorithm>
#include <functional>
#include <iterator>
#include <stdexcept>
#include <string>
#include <vector>

#include <fmt/core.h>

namespace asmc {

/**
 * Determine whether a vector is strictly increasing.
 *
 * @tparam T the type over which the vector is templated
 * @param vec vector to test for monotonicity
 * @return whether the vector is strictly increasing
 */
template <typename T> bool isStrictlyIncreasing(std::vector<T> vec) {
  return std::adjacent_find(vec.begin(), vec.end(), std::greater_equal<T>()) == vec.end();
}

/**
 * Determine whether a vector is increasing.
 *
 * @tparam T the type over which the vector is templated
 * @param vec vector to test for monotonicity
 * @return whether the vector is increasing
 */
template <typename T> bool isIncreasing(std::vector<T> vec) {
  return std::adjacent_find(vec.begin(), vec.end(), std::greater<T>()) == vec.end();
}

/**
 * Throw if any element of a vector is less than the one before it. Equal neighbours are allowed.
 *
 * @tparam T the type over which the vector is templated
 * @param vec vector to check
 * @param description what the vector holds, for the error message, e.g. "map file x.map physical positions"
 * @throws std::runtime_error naming the first pair of neighbours that decrease
 */
template <typename T> void throwIfDecreasing(const std::vector<T>& vec, const std::string& description)
{
  const auto firstDecrease = std::adjacent_find(vec.begin(), vec.end(), std::greater<T>());
  if (firstDecrease != vec.end()) {
    const auto index = std::distance(vec.begin(), firstDecrease);
    throw std::runtime_error(
        fmt::format("Error: {} must not decrease, but indices {} and {} have consecutive values {} and {}\n",
                    description, index, index + 1, *firstDecrease, *(firstDecrease + 1)));
  }
}

} // namespace asmc

#endif // DATA_MODULE_VECTOR_UTILS_HPP
