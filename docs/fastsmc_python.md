# FastSMC Python API

- [Examples using the Python bindings](#examples-using-the-python-bindings)
- [API](#api)
  - [FastSMC](#fastsmc)
  - [DecodingParams](#decodingparams)
  - [BinaryDataReader](#binarydatareader)

FastSMC includes Python bindings which can be installed using pip:

```
pip install asmc-asmc
```

Before reading further you may wish to read the [FastSMC docs](./fastsmc.md).
In particular, these sections are directly relevant:
- [Summary (TL;DR)](./fastsmc.md#input-file-formats)
- [Input/output file formats](./fastsmc.md#output-format)
- [Tools, scripts, and analyses](./fastsmc.md#binary-output)
- [Precomputed decoding quantities](./fastsmc.md#relationship-to-asmc)

And, from the [ASMC docs](./asmc.md):
- [Precomputed decoding quantities](./asmc.md#precomputed-decoding-quantities)

## Examples using the Python bindings

See the `notebooks` directory for examples.
There are two Jupyter notebooks:
- a [minimal working example](../notebooks/fastsmc-minimal.ipynb), where sensible defaults for parameters are chosen automatically
- a [more detailed example](../notebooks/fastsmc.ipynb) that demonstrates how to customise parameters, how to convert the binary file to text format, and how to analyse the output if it is too large to fit in memory.

## API

The core Python API for FastSMC consists of the following classes:
- `FastSMC`
- `DecodingParams`
- `BinaryDataReader`

### FastSMC

The main `FastSMC` object can be constructed minimally with an input file root, a decoding quantities file, and an output directory.
Simply construct a FastSMC object and call `run()` to generate output in the output file root:

```python
fast_smc = FastSMC(in_dir=input_files_root, dq_file=dq_file, out_dir=output_files_root)
fast_smc.run()
```

This creates a FastSMC object with sensible defaults.
To fine-tune parameters you can instead create the FastSMC object with an instance of `DecodingParams`.

### DecodingParams

Create an empty `DecodingParams` object:

```python
params = DecodingParams()
```

The following parameters can be set:

```python
params.decodingQuantFile = dq_file
params.inFileRoot = input_files_root
params.mapFile = map_file  # Optional override for .map file, if not in input_files_root
params.outFileRoot = output_files_root
params.decodingModeString = 'array'
params.usingCSFS = True
params.batchSize = 32
params.recallThreshold = 3
params.min_m = 1.5
params.hashing = True
params.FastSMC = True
params.BIN_OUT = True
params.outputIbdSegmentLength = True
params.time = 50
params.noConditionalAgeEstimates = True
params.doPerPairMAP = True
params.doPerPairPosteriorMean = True
params.hashingOnly = False

# Hashing options, as on the command line (defaults shown)
params.skip = 0.0      # Skip words with (seeds/samples) less than this value
params.min_maf = 0.0   # Minimum minor allele frequency
params.gap = 1         # Allowed gaps
params.max_seeds = 0   # Dynamic hash seed cutoff (0 is off)
```

> Note: the `hashingOnly` flag has not been extensively tested.
You may also want to look into [this repository](https://github.com/gusevlab/germline2) for a standalone version.

Finally, you can validate that the parameters are consistent for running FastSMC:

```python
assert params.validateParamsFastSMC()
```

Then, construct and run a `FastSMC` object using these parameters:

```python
fast_smc = FastSMC(params)
fast_smc.run()
```

### BinaryDataReader

If you turn on `BIN_OUT` in the decoding parameters, the `BinaryDataReader` class can read sequential lines in a file.
This is useful particularly if the output is too large to process entirely in memory.

```python
binary_data_reader = BinaryDataReader(output_files_root + '.1.1.FastSMC.bibd.gz')

while binary_data_reader.moreLinesInFile():
    line = binary_data_reader.getNextLine()
```

For each line, the following attributes and methods are available:

```python
line.ind1FamId
line.ind1Id
line.ind1Hap
line.ind2FamId
line.ind2Id
line.ind2Hap
line.chromosome
line.ibdStart
line.ibdEnd
line.lengthInCentimorgans
line.ibdScore
line.postEst
line.mapEst  # the maximum-likelihood age estimate, not a MAP: see "Output format" in fastsmc.md

line.toString()
```
