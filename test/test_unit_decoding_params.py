import pathlib
import sys
import unittest

from asmc.asmc import DecodingParams, DecodingMode, DecodingModeOverall

data_dir = pathlib.Path(__file__).resolve().parent.parent / 'ASMC_data'
if not data_dir.exists():
    print(f'ERROR. {data_dir} does not exist. Did you clone ASMC recursively with submodules?')
    sys.exit()


class TestDecodingParams(unittest.TestCase):

    def setUp(self):
        self.inFileRoot = str(data_dir / 'examples' / 'asmc' / 'exampleFile.n300.array')
        self.decodingQuantFile = str(data_dir / 'decoding_quantities' / '30-100-2000_CEU.decodingQuantities.gz')

    def test_array_folded(self):
        params = DecodingParams(self.inFileRoot, self.decodingQuantFile)
        self.assertEqual(params.decodingMode, DecodingMode.arrayFolded)
        self.assertEqual(params.compress, False)

    def test_sequence_folded(self):
        params = DecodingParams(self.inFileRoot, self.decodingQuantFile,
                                compress=True, skip_CSFS_distance=float('nan'),
                                decoding_mode_string="sequence")
        self.assertEqual(params.decodingMode, DecodingMode.sequenceFolded)
        self.assertEqual(params.compress, True)

    def test_sequence(self):
        params = DecodingParams(self.inFileRoot, self.decodingQuantFile,
                                decoding_mode_string="sequence",
                                use_ancestral=True)
        self.assertEqual(params.decodingMode, DecodingMode.sequence)

    def test_compress_without_skip_csfs_distance(self):
        params = DecodingParams(self.inFileRoot, self.decodingQuantFile, compress=True)
        self.assertEqual(params.skipCSFSdistance, float('inf'))

    def test_using_csfs_false_turns_the_csfs_off(self):
        # The default distance of 0 used to turn using_CSFS back on, so using_CSFS=False did nothing
        params = DecodingParams(self.inFileRoot, self.decodingQuantFile, using_CSFS=False)
        self.assertEqual(params.skipCSFSdistance, float('inf'))
        self.assertFalse(params.usingCSFS)
        with self.assertRaises(ValueError):
            DecodingParams(self.inFileRoot, self.decodingQuantFile, using_CSFS=False, skip_CSFS_distance=0.1)

    def test_invalid_parameters_raise_instead_of_exiting(self):
        with self.assertRaises(ValueError):
            DecodingParams(self.inFileRoot, self.decodingQuantFile, decoding_mode_string="nonsense")
        with self.assertRaises(ValueError):
            DecodingParams(self.inFileRoot, self.decodingQuantFile, compress=True, skip_CSFS_distance=0.1)

    def test_positional_fastsmc_flag_selects_the_fastsmc_constructor(self):
        # A bool is a Python int, so this used to match the ASMC constructor with jobs = True
        params = DecodingParams(self.inFileRoot, self.decodingQuantFile, '', True)
        self.assertTrue(params.FastSMC)
        self.assertTrue(params.hashing)

    def test_positional_jobs_still_selects_the_asmc_constructor(self):
        params = DecodingParams(self.inFileRoot, self.decodingQuantFile, '', 1)
        self.assertFalse(params.FastSMC)
        self.assertEqual(params.jobs, 1)

    def test_fastsmc_hashing_options_are_exposed(self):
        params = DecodingParams()
        for name, value in (('hashingOnly', True), ('skip', 0.5), ('gap', 2), ('max_seeds', 10), ('min_maf', 0.25)):
            setattr(params, name, value)
            self.assertEqual(getattr(params, name), value)

    def test_default_constructor_sets_the_decoding_mode(self):
        params = DecodingParams()
        self.assertEqual(params.decodingModeOverall, DecodingModeOverall.array)
        self.assertEqual(params.decodingMode, DecodingMode.arrayFolded)
        self.assertTrue(params.foldData)

    def test_process_options_resolves_fields_set_after_construction(self):
        params = DecodingParams()
        params.inFileRoot = self.inFileRoot
        params.decodingQuantFile = self.decodingQuantFile
        params.decodingModeString = 'sequence'
        params.processOptions()
        self.assertEqual(params.decodingModeOverall, DecodingModeOverall.sequence)
        self.assertEqual(params.decodingMode, DecodingMode.sequenceFolded)
        self.assertTrue(params.decodingSequence)


if __name__ == "__main__":
    unittest.main()
