# Monte Carlo Simulation and Space-Time Event Classification in a Dual-Phase Liquid Xenon Detector

**Logan Peschieras | November 2026 | Version 1.0.0**

An independent scientific computing project investigating gamma-ray
transport, detector response, event reconstruction, and multi-site
background identification in a simplified dual-phase liquid xenon
time projection chamber (TPC).

The project combines Geant4, NEST, ROOT-format data, and Python.
Its motivation comes from liquid xenon rare-event experiments,
including XLZD.

## Detector model

![Detector geometry](results/figures/figS1_detector_geometry.png)

| Parameter | Value |
|---|---:|
| Active material | Liquid xenon |
| Active mass | 18.22 kg |
| Active radius | 100 mm |
| Active height | 200 mm |
| Xenon density | 2.9 g/cm³ |
| Electric drift field | 500 V/cm |
| Electron drift velocity | 1.5 mm/µs |
| Electron lifetime | 500 µs |
| Extraction efficiency | 95% |
| Photosensor channels | 69 |
| Primary gamma-ray energy | 1 MeV |

The optical response and charge transport are parameterized.
The geometry is not a model of the actual XLZD detector.

## Simulation pipeline

1. Geant4 particle transport and energy deposition.
2. Interaction-site reconstruction from particle ancestry.
3. NEST scintillation and ionization quanta generation.
4. Electron attachment, diffusion, extraction, and S2 production.
5. Multi-channel waveform generation and electronic noise.
6. Pulse detection and position reconstruction.
7. Temporal and space-time multi-site classification.
8. Fiducial selection and statistical performance evaluation.

![Waveform examples](results/figures/figS2_waveform_examples.png)

## Scientific results

The scientific transport datasets contain 50,000 primary gamma rays.
The independent classifier evaluation uses 4,635 selected full-energy
events from separate transport simulations.

![Classifier performance](results/figures/fig02_classifier_performance.png)

| Independent validation metric | Internal source | External source |
|---|---:|---:|
| Primary gamma rays | 20,000 | 20,000 |
| Full-energy events | 8,425 | 10,508 |
| Classifier evaluation sample | 2,217 | 2,418 |
| Temporal multi-site efficiency | 71.20% | 72.80% |
| Combined multi-site efficiency | 95.73% | 94.13% |
| Exact-single false-positive rate | 2.39% | 2.54% |
| Adjusted upper FPR confidence bound | 3.81% | 3.79% |

The combined classifier identifies multi-site interactions that
cannot be resolved using S2 pulse separation alone.

The classifier calibration was frozen before evaluation on the
independent transport geometries. Both populations satisfy the
predefined global exact-single false-positive requirement of 5%
at the specified simultaneous confidence level.

![Efficiency versus separation](results/figures/fig03_efficiency_vs_separation.png)

With a 20 mm fiducial margin, the classifier and fiducial selection
reject an estimated 95.09% of external full-energy gamma-ray events.
The retained geometrical volume is 51.2% of the active volume.

![Fiducial selection](results/figures/fig04_fiducial_selection.png)

This rejection fraction is conditional on full-energy deposition.
It is not a rejection efficiency for all radioactive backgrounds
or a measurement of dark matter sensitivity.

## Technical report

Read the complete [technical report](results/TECHNICAL_REPORT.md)
for the mathematical model, validation methods, statistical
uncertainties, systematic variations, limitations, and references.

Additional results:

- [Gamma-ray energy deposition](results/figures/fig01_gamma_energy_deposition.png)
- [Residual multi-site contamination](results/figures/fig05_residual_contamination.png)
- [Numerical results](results/tables/)
- [Scientific figures](results/figures/)

## Repository structure

```text
geant4/          Internal and external particle transport
pipeline/        Python analysis and reproduction scripts
data/reference/  Archived inputs and reference results
results/         Technical report, figures, and tables
licenses/        Applicable software and content licenses
work/            Local generated files (excluded from Git)
```

## Python installation

Create the pinned analysis environment:

```bash
conda env create -f environment.yml
conda activate lxe-tpc-analysis
```

The tested analysis environment uses Python 3.11.18,
nestpy 2.1.3, NumPy 2.4.6, SciPy 1.17.1,
uproot 5.7.7, Awkward Array 2.14.0, and Matplotlib 3.11.2.

## Reproduce the archived analysis

From the repository root:

```bash
python pipeline/reproduce.py
```

This verifies the release checksums, reconstructs the archived
interaction topologies, audits the frozen classifier, reproduces
the scientific audit, and regenerates the numerical tables,
technical report, and seven figures.

For additional stochastic classifier replay:

```bash
python pipeline/reproduce.py --stochastic
```

The stochastic replay uses the same archived transport geometries
with new detector-response realizations. It does not generate
independent Geant4 transport geometries.

Each execution creates an isolated directory under `work/`.
The archived reference files remain unchanged.

## Geant4 compilation

Geant4 11.4.3 and CMake are required.
The tested platform is macOS on Apple Silicon.

Activate an environment containing Geant4 and its dependencies:

```bash
conda activate geant4
```

Compile both source configurations:

```bash
for source in internal external; do
    cmake -S "geant4/$source" -B "build-$source"         -DCMAKE_PREFIX_PATH="$CONDA_PREFIX"         -DCMAKE_BUILD_TYPE=Release
    cmake --build "build-$source" -j 4
done
```

If CMake selects an incompatible Expat installation on macOS,
add the following options to the configuration command:

```bash
-DEXPAT_LIBRARY="$CONDA_PREFIX/lib/libexpat.dylib"
-DEXPAT_INCLUDE_DIR="$CONDA_PREFIX/include"
```

For a small internal-source execution test:

```bash
mkdir -p work/manual-smoke/internal

printf '/random/setSeeds 10512026 8172635
/run/initialize
/run/beamOn 100
'     > work/manual-smoke/internal/smoke.mac

cd work/manual-smoke/internal
../../../build-internal/exampleB1 smoke.mac
cd ../../..
```

Use a separate output directory for the external executable.
Both executables currently use the same ROOT output filename.

## Reproducibility status

The release source implementations have been compiled and executed
successfully. Both generated valid ROOT datasets in 100-event
smoke tests, with exact recorded energy accounting.

A fresh pinned Python environment reproduced the archived
topologies, scientific audit, numerical tables, and technical report.
All seven publication figures were regenerated.

Stochastic classifier replay gave:

| Metric | Internal | External |
|---|---:|---:|
| Combined multi-site efficiency | 95.73% | 93.67% |
| Exact-single false-positive rate | 2.25% | 2.76% |
| Adjusted upper FPR bound | 3.63% | 4.05% |

These results support reproducibility of the scientific conclusions,
but do not establish formal statistical equivalence.

The archived calibration and selected intermediate datasets are
required for the final analysis. Not all historical development
and calibration-generation scripts were retained.

## Limitations

- Simplified detector geometry and parameterized optical response.
- No experimental detector calibration or validation.
- Known interaction time assumed for drift reconstruction.
- Approximate transverse diffusion boundary treatment.
- No explicit control of the NEST internal random-number generator.
- Global false-positive validation does not establish uniform
  performance throughout the detector.
- Reduced classification efficiency for closely spaced interactions.
- Monoenergetic gamma-ray study rather than a complete background model.
- No WIMP sensitivity or actual XLZD performance prediction.

## Citation

Logan Peschieras (2026).
*Monte Carlo Simulation and Space-Time Event Classification in a
Dual-Phase Liquid Xenon Detector*. Version 1.0.0.

See [CITATION.cff](CITATION.cff) for machine-readable citation metadata.

## Licensing

Original Python code: MIT.

Geant4-derived code: Geant4 Software License.

Original datasets, scientific figures, numerical tables, and technical
report: CC BY 4.0.

See [LICENSE](LICENSE), [NOTICE.md](NOTICE.md), and the
[licenses directory](licenses/).

This is an independent project and is not an official XLZD
collaboration simulation.
