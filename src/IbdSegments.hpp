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

#ifndef ASMC_IBD_SEGMENTS_HPP
#define ASMC_IBD_SEGMENTS_HPP

#include <Eigen/Core>

#include <cassert>
#include <cstddef>
#include <vector>

// How FastSMC turns one pair's per-site posteriors into IBD segments. HMM::writePerPairOutputFastSMC reads each site
// with readSitePosterior, classifies it with ibdClass and feeds it to an IbdSegmentTracker, which reports each
// finished segment for HMM::writePairIBD to write.

namespace asmc
{

/// The class of a site whose probability of being IBD is below probabilityThreshold
constexpr int noIbdClass = -1;

/**
 * The IBD class of a site: 0 if its probability of being IBD is at least 1000 x probabilityThreshold, 1 if at least
 * 100 x, 2 if at least 10 x, 3 if at least 1 x, and noIbdClass otherwise. A segment never spans two classes.
 *
 * @param ibdProbability the posterior probability that the pair's TMRCA is below the IBD time threshold
 * @param probabilityThreshold the prior probability of the same, so that the classes are ratios to the prior
 */
int ibdClass(float ibdProbability, float probabilityThreshold);

/**
 * Read one pair's posterior at one site from a batch of posteriors, and return its probability of being IBD.
 *
 * @param posteriors the batch, laid out [(site * numStates + state) * batchSize + pair]
 * @param ibdStates the number of states below the IBD time threshold, whose posteriors are summed
 * @param sitePosterior filled with the posterior of each of its first sitePosterior.size() states; may be empty
 * @return the sum of the posterior over the first ibdStates states
 */
float readSitePosterior(const Eigen::ArrayXf& posteriors, long int site, int numStates, int batchSize, int pair,
                        unsigned ibdStates, std::vector<float>& sitePosterior);

/// A finished IBD segment, as IbdSegmentTracker reports it. summedPosterior is valid only during the report.
struct IbdSegment {
  unsigned firstSite;
  unsigned lastSite;                         // inclusive
  float ibdProbabilitySum;                   // the sites' probabilities of being IBD, summed
  const std::vector<float>& summedPosterior; // each state's posterior summed over the sites; empty if not tracked
};

/**
 * Turns one pair's sites, given in order, into IBD segments: maximal runs of consecutive sites in the same IBD class
 * (see ibdClass). Call addSite for each site and then finish, and reset before the next pair. The tracker owns the
 * summed posterior, so one tracker serves every pair of a batch without allocating.
 */
class IbdSegmentTracker
{
public:
  /// @param numStates the number of states whose posterior is summed over each segment, or 0 to sum none
  explicit IbdSegmentTracker(std::size_t numStates) : m_summedPosterior(numStates, 0.f)
  {
  }

  /// Forget any open segment, ready for the next pair
  void reset()
  {
    m_openClass = noIbdClass;
  }

  /**
   * Add the next site. A site in a different class from the open segment ends that segment and, unless it is in
   * noIbdClass, starts a new one.
   *
   * @param sitePosterior the site's posterior for at least numStates states
   * @param onSegment called with an IbdSegment for the segment this site ends, if any
   */
  template <typename OnSegment>
  void addSite(const unsigned site, const int siteClass, const float ibdProbability,
               const std::vector<float>& sitePosterior, const OnSegment& onSegment)
  {
    assert(sitePosterior.size() >= m_summedPosterior.size());
    if (siteClass != noIbdClass && siteClass == m_openClass) {
      m_lastSite = site;
      m_ibdProbabilitySum += ibdProbability;
      for (std::size_t state = 0; state < m_summedPosterior.size(); ++state) {
        m_summedPosterior[state] += sitePosterior[state];
      }
      return;
    }

    finish(onSegment);
    if (siteClass != noIbdClass) {
      m_openClass = siteClass;
      m_firstSite = site;
      m_lastSite = site;
      m_ibdProbabilitySum = ibdProbability;
      for (std::size_t state = 0; state < m_summedPosterior.size(); ++state) {
        m_summedPosterior[state] = sitePosterior[state];
      }
    }
  }

  /// End the open segment, if any, calling onSegment with it. Call after the last site.
  template <typename OnSegment> void finish(const OnSegment& onSegment)
  {
    if (m_openClass != noIbdClass) {
      onSegment(IbdSegment{m_firstSite, m_lastSite, m_ibdProbabilitySum, m_summedPosterior});
      m_openClass = noIbdClass;
    }
  }

private:
  // The open segment, if m_openClass is not noIbdClass
  int m_openClass = noIbdClass;
  unsigned m_firstSite = 0u;
  unsigned m_lastSite = 0u;
  float m_ibdProbabilitySum = 0.f;
  std::vector<float> m_summedPosterior;
};

} // namespace asmc

#endif // ASMC_IBD_SEGMENTS_HPP
