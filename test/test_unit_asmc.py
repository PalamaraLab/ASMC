import numpy as np

import pathlib
import sys
import shutil
import tempfile
import unittest

from asmc.asmc import *

data_dir = pathlib.Path(__file__).resolve().parent.parent / 'ASMC_data'
if not data_dir.exists():
    print(f'ERROR. {data_dir} does not exist. Did you clone ASMC recursively with submodules?')
    sys.exit()


class TestASMC(unittest.TestCase):

    def setUp(self):
        inFileRoot = str(data_dir / 'examples' / 'asmc' / 'exampleFile.n300.array')
        decodingQuantFile = str(data_dir / 'decoding_quantities' / '30-100-2000_CEU.decodingQuantities.gz')
        self.sequenceLength = Data.countHapLines(inFileRoot)
        params = DecodingParams(inFileRoot, decodingQuantFile)
        self.data = Data(params)
        self.hmm = HMM(self.data, params)

    def test_initialization(self):
        self.assertGreater(len(self.data.individuals), 20)

    def test_sum_over_pairs_shape(self):
        ret = self.hmm.getDecodingReturnValues()
        self.assertEqual(ret.sumOverPairs.shape,
                         (self.sequenceLength, self.hmm.getDecodingQuantities().states))

    def test_decode_pair(self):
        self.assertEqual(len(self.hmm.getBatchBuffer()), 0)
        self.hmm.decodePair(0, 9)
        self.assertEqual(len(self.hmm.getBatchBuffer()), 4)
        self.hmm.decodePair(1, 1)
        self.assertEqual(len(self.hmm.getBatchBuffer()), 5)

    def test_decode_pairs(self):
        self.assertEqual(len(self.hmm.getBatchBuffer()), 0)
        self.hmm.decodePairs([0, 1], [9, 1])
        self.assertEqual(len(self.hmm.getBatchBuffer()), 5)

    def test_decode_pair_observation(self):
        self.assertEqual(len(self.hmm.getDecodingQuantities().discretization),
                         len(self.hmm.getDecodingQuantities().expectedTimes) + 1)
        self.assertEqual(self.data.sites, self.sequenceLength)

        for p in [
            self.hmm.makePairObs(1, 0, 2, 0),
            self.hmm.makePairObs(1, 0, 1, 0),
            self.hmm.makePairObs(2, 0, 2, 0)]:
            d = self.hmm.decode(p)
            self.assertEqual(len(d), len(self.hmm.getDecodingQuantities().expectedTimes))
            for i in range(len(d)):
                self.assertEqual(len(d[i]), self.data.sites)

    def test_finish_decoding(self):
        self.assertEqual(len(self.hmm.getBatchBuffer()), 0)
        self.hmm.decodePair(0, 9)
        self.assertEqual(len(self.hmm.getBatchBuffer()), 4)
        self.hmm.finishDecoding()
        self.assertEqual(len(self.hmm.getBatchBuffer()), 0)

    def test_fill_up_buffer(self):
        for i in range(1, (64 // 4) + 1):
            self.hmm.decodePair(0, i)
        # buffer should be empty now
        self.assertEqual(len(self.hmm.getBatchBuffer()), 0)


class TestASMCDecodingParams(unittest.TestCase):
    def test_no_compress(self):
        inFileRoot = str(data_dir / 'examples' / 'asmc' / 'exampleFile.n300.array')
        decodingQuantFile = str(data_dir / 'decoding_quantities' / '30-100-2000_CEU.decodingQuantities.gz')
        params = DecodingParams(inFileRoot, decodingQuantFile, compress=True,
                                skip_CSFS_distance=float('nan'))

        self.assertEqual(params.compress, True)
        self.assertEqual(params.skipCSFSdistance, float('inf'))

        data = Data(params)
        hmm = HMM(data, params)

        p = hmm.makePairObs(1, 0, 2, 0)
        d = hmm.decode(p)
        self.assertEqual(len(d), len(hmm.getDecodingQuantities().expectedTimes))
        for i in range(len(d)):
            self.assertEqual(len(d[i]), data.sites)

    def test_with_explicit_map_file(self):

        # Copy the input to a temporary directory without its map, and the map elsewhere under another name, so the
        # data can only be read if map_file is used
        temp_dir = pathlib.Path(tempfile.mkdtemp())
        example_root = data_dir / 'examples' / 'asmc' / 'exampleFile.n300.array'
        shutil.copy(f'{example_root}.hap.gz', temp_dir / 'input.hap.gz')
        shutil.copy(f'{example_root}.samples', temp_dir / 'input.samples')
        shutil.copy(f'{example_root}.map.gz', temp_dir / 'another_name.map.gz')

        inFileRoot = str(temp_dir / 'input')
        decodingQuantFile = str(data_dir / 'decoding_quantities' / '30-100-2000_CEU.decodingQuantities.gz')
        params = DecodingParams(inFileRoot, decodingQuantFile, compress=True,
                                skip_CSFS_distance=float('nan'), map_file=str(temp_dir / 'another_name.map.gz'))

        self.assertEqual(params.compress, True)
        self.assertEqual(params.skipCSFSdistance, float('inf'))

        data = Data(params)
        hmm = HMM(data, params)

        p = hmm.makePairObs(1, 0, 2, 0)
        d = hmm.decode(p)
        self.assertEqual(len(d), len(hmm.getDecodingQuantities().expectedTimes))
        for i in range(len(d)):
            self.assertEqual(len(d[i]), data.sites)


class TestASMCDecodePairsAPI(unittest.TestCase):
    def test_decode_pairs_array(self):

        input_files_root = str(data_dir / 'examples' / 'asmc' / 'exampleFile.n300.array')
        dq_file = str(data_dir / 'decoding_quantities' / '30-100-2000_CEU.decodingQuantities.gz')

        asmc = ASMC(input_files_root, dq_file)

        asmc.set_store_per_pair_posterior_mean(True)  # <-- true by default; others false by default
        asmc.set_store_per_pair_map(True)
        asmc.set_store_per_pair_posterior(True)
        asmc.set_store_sum_of_posterior(True)

        a = [1, 2, 3]
        b = [2, 3, 4]
        asmc.decode_pairs(a, b)

        return_vals = asmc.get_copy_of_results()

        self.assertEqual(len(return_vals.per_pair_indices), 3)

        # 0.1% margin in this test as the results can vary between pure and avx/sse
        self.assertAlmostEqual(return_vals.per_pair_posterior_means[0, 0], 15968.91016, delta=15968.91016 * 0.001)
        self.assertAlmostEqual(return_vals.per_pair_posterior_means[1, 8], 27963.49805, delta=27963.49805 * 0.001)
        self.assertAlmostEqual(return_vals.per_pair_posterior_means[2, 29], 48573.32812, delta=48573.32812 * 0.001)

        self.assertEqual(return_vals.per_pair_MAPs[0, 0], 29)
        self.assertEqual(return_vals.per_pair_MAPs[1, 1234], 65)
        self.assertEqual(return_vals.per_pair_MAPs[2, 7], 33)

        for posterior in return_vals.per_pair_posteriors:
            self.assertTrue(np.allclose(np.sum(posterior, axis=0), 1.0, 1e-2))

    def test_decoding_mode_passed_as_the_output_root_raises(self):
        # ASMC(root, dq, 'sequence') used to write to 'sequence' and decode sequence data in array mode
        input_files_root = str(data_dir / 'examples' / 'asmc' / 'exampleFile.n300')
        dq_file = str(data_dir / 'decoding_quantities' / '30-100-2000_CEU.decodingQuantities.gz')
        with self.assertRaises(ValueError):
            ASMC(input_files_root, dq_file, 'sequence')

    def test_decode_pairs_sequence(self):

        input_files_root = str(data_dir / 'examples' / 'asmc' / 'exampleFile.n300')
        dq_file = str(data_dir / 'decoding_quantities' / '30-100-2000_CEU.decodingQuantities.gz')

        asmc = ASMC(input_files_root, dq_file, '', 'sequence')

        asmc.set_store_per_pair_posterior_mean(True)  # <-- true by default; others false by default
        asmc.set_store_per_pair_map(True)
        asmc.set_store_per_pair_posterior(True)
        asmc.set_store_sum_of_posterior(True)

        a = [5, 6]
        b = [7, 8]
        asmc.decode_pairs(a, b)

        return_vals = asmc.get_copy_of_results()

        self.assertEqual(len(return_vals.per_pair_indices), 2)

        # 0.1% margin in this test as the results can vary between pure and avx/sse
        self.assertAlmostEqual(return_vals.per_pair_posterior_means[0, 0], 811.83643, delta=811.83643 * 0.001)
        self.assertAlmostEqual(return_vals.per_pair_posterior_means[1, 8], 18602.49805, delta=18602.49805 * 0.001)

        self.assertEqual(return_vals.per_pair_MAPs[0, 0], 16)
        self.assertEqual(return_vals.per_pair_MAPs[1, 1234], 61)

        for posterior in return_vals.per_pair_posteriors:
            self.assertTrue(np.allclose(np.sum(posterior, axis=0), 1.0, 1e-2))

    def test_decode_pairs_parallel_matches_decode_pairs(self):

        input_files_root = str(data_dir / 'examples' / 'asmc' / 'exampleFile.n300.array')
        dq_file = str(data_dir / 'decoding_quantities' / '30-100-2000_CEU.decodingQuantities.gz')

        asmc = ASMC(input_files_root, dq_file)
        asmc.set_store_per_pair_map(True)

        # 70 pairs fill more than one batch at the default batch size of 64
        a = list(range(0, 140, 2))
        b = list(range(299, 89, -3))

        # Asking for the sum of posteriors too makes decode_pairs use the full-table path
        asmc.set_store_sum_of_posterior(True)
        asmc.decode_pairs(a, b)
        expected = asmc.get_copy_of_results()
        asmc.set_store_sum_of_posterior(False)

        asmc.decode_pairs_parallel(a, b, n_threads=2)
        actual = asmc.get_copy_of_results()

        self.assertEqual(actual.per_pair_indices, expected.per_pair_indices)
        self.assertTrue(np.array_equal(actual.per_pair_posterior_means, expected.per_pair_posterior_means))
        self.assertTrue(np.array_equal(actual.per_pair_MAPs, expected.per_pair_MAPs))

    def test_decode_pairs_parallel_rejects_full_posteriors(self):

        input_files_root = str(data_dir / 'examples' / 'asmc' / 'exampleFile.n300.array')
        dq_file = str(data_dir / 'decoding_quantities' / '30-100-2000_CEU.decodingQuantities.gz')

        asmc = ASMC(input_files_root, dq_file)
        asmc.set_store_per_pair_posterior(True)

        with self.assertRaises(ValueError):
            asmc.decode_pairs_parallel([1, 2], [3, 4], n_threads=2)

    def test_results_keep_the_values_of_their_own_decode(self):
        input_files_root = str(data_dir / 'examples' / 'asmc' / 'exampleFile.n300.array')
        dq_file = str(data_dir / 'decoding_quantities' / '30-100-2000_CEU.decodingQuantities.gz')

        asmc = ASMC(input_files_root, dq_file)
        asmc.decode_pairs([1, 2], [3, 4])
        expected = np.array(asmc.get_copy_of_results().per_pair_posterior_means)
        means_view = asmc.get_ref_of_results().per_pair_posterior_means

        # The same number of pairs used to overwrite the view's values in place
        asmc.decode_pairs([5, 6], [7, 8])
        np.testing.assert_array_equal(means_view, expected)

        # More pairs used to reallocate the results, leaving the view pointing at freed memory
        asmc.decode_pairs([5, 6, 7], [8, 9, 10])
        np.testing.assert_array_equal(means_view, expected)
        self.assertEqual(asmc.get_ref_of_results().per_pair_posterior_means.shape[0], 3)

    def test_an_output_switched_off_is_not_left_from_the_previous_decode(self):
        input_files_root = str(data_dir / 'examples' / 'asmc' / 'exampleFile.n300.array')
        dq_file = str(data_dir / 'decoding_quantities' / '30-100-2000_CEU.decodingQuantities.gz')

        asmc = ASMC(input_files_root, dq_file)
        asmc.set_store_per_pair_map(True)
        asmc.decode_pairs([1, 2], [3, 4])
        self.assertEqual(asmc.get_copy_of_results().per_pair_MAPs.shape[0], 2)

        asmc.set_store_per_pair_map(False)
        asmc.decode_pairs([1, 2], [3, 4])
        self.assertEqual(asmc.get_copy_of_results().per_pair_MAPs.size, 0)

    def test_first_site_can_be_passed_by_keyword(self):
        input_files_root = str(data_dir / 'examples' / 'asmc' / 'exampleFile.n300.array')
        dq_file = str(data_dir / 'decoding_quantities' / '30-100-2000_CEU.decodingQuantities.gz')

        # `from` is a Python keyword, so the argument is named from_, as in cluster_chunk
        asmc = ASMC(input_files_root, dq_file)
        asmc.decode_pairs([1, 2], [3, 4], from_=100, to=110)
        self.assertEqual(asmc.get_copy_of_results().per_pair_posterior_means.shape, (2, 10))
        asmc.decode_pairs_parallel([1, 2], [3, 4], from_=100, to=120, n_threads=1)
        self.assertEqual(asmc.get_copy_of_results().per_pair_posterior_means.shape, (2, 20))


if __name__ == "__main__":
    unittest.main()
