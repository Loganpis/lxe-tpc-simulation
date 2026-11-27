# Monte Carlo Simulation and Space-Time Event Classification in a Dual-Phase Liquid Xenon Detector

**Author:** Logan Peschieras  
**Date:** November 2026  
**Project type:** Independent computational physics project

## Abstract

A simplified dual-phase liquid xenon detector was developed
using Geant4, ROOT, NEST, and Python to investigate gamma-ray
transport, detector response, event reconstruction, and
multi-site background identification.

A classifier combining temporal S2 pulse separation with
a joint spatial-temporal statistic was developed and tested
on independent Monte Carlo event populations.

For 1 MeV gamma rays, the combined classifier achieved
multi-site identification efficiencies of 95.73% and
94.13% for internal and external sources, respectively.
The corresponding exact-single false-positive rates were
2.39% and 2.54%.

Both populations satisfied a predefined 5% false-positive
requirement using simultaneous one-sided confidence bounds.

Combining classification with a 20 mm fiducial margin
rejected approximately 95.09% of external full-energy
gamma events while retaining 51.2% of the geometric
detector volume.

The results demonstrate the potential of spatial-temporal
S2 information for event classification within a simplified
detector model. They do not constitute a quantitative
performance prediction for an experimental detector.

## 1. Scientific motivation

Dual-phase liquid xenon time projection chambers measure
prompt scintillation (S1) and delayed electroluminescence
(S2) following particle interactions.

The spatial and temporal properties of these signals
provide information about deposited energy and interaction
topology.

Gamma rays can deposit energy at multiple locations through
successive Compton scattering and photoelectric absorption.
Interactions that occur sufficiently close together may
produce overlapping S2 pulses.

This project investigates whether spatial-temporal signal
information can improve the identification of such events
relative to temporal pulse separation alone.

The project is motivated by detector physics relevant to
large liquid xenon experiments, including XLZD [6].

## 2. Detector geometry

The simulated active volume is a cylindrical liquid xenon
target surrounded by an air-filled world volume.

| Parameter | Value |
|---|---:|
| Active radius | 100 mm |
| Active height | 200 mm |
| Xenon density | 2.9 g/cm³ |
| Active mass | 18.22 kg |
| Temperature | 165 K |
| Electric field | 500 V/cm |
| Electron drift velocity | 1.5 mm/µs |
| Electron lifetime | 500 µs |
| Extraction efficiency | 95% |
| Longitudinal diffusion | 25 cm²/s |
| Transverse diffusion | 80 cm²/s |
| Central S1 detection probability | 0.10 |
| Central S2 gain | 20 PE/electron |
| Photosensor channels | 69 |
| Waveform sampling interval | 50 ns |

The detector response parameters are prescribed simulation
inputs rather than experimentally measured calibration
constants.


![Detector geometry](figures/figS1_detector_geometry.png)

**Supplementary Figure S1.** Active-volume geometry
and modeled photosensor centers. The interaction
locations and electron drift arrows are illustrative.
The dashed boundary represents a 20 mm fiducial
margin. Gas-phase electroluminescence is modeled
parametrically rather than as an explicit Geant4
gas volume.

## 3. Particle transport

Geant4 11.4.3 was used to simulate gamma-ray interactions
and secondary particle transport [1,2].

Two source populations were considered:

- Internal gamma rays generated uniformly throughout
  the active xenon volume with isotropic directions.
- External gamma rays generated according to an isotropic
  incident surface flux.

Both populations used a primary gamma energy of 1 MeV.

Energy deposition, particle ancestry, interaction processes,
and spatial coordinates were recorded in ROOT files [3].

Interaction sites were reconstructed using particle
ancestry and electromagnetic interaction information.
Secondary electron energy depositions were associated
with their originating interaction sites.

A significant interaction site was defined as a site
with a deposited energy of at least 10 keV.

An exact-single event contains one reconstructed truth
interaction site. A threshold-single event contains one
significant site but may contain additional sub-threshold
interactions.

## 4. Detector response

### 4.1 Scintillation and ionization

NEST was used to generate correlated scintillation photon
and ionization electron populations for individual
interaction sites [4,5].

The detector response included:

- Position-dependent S1 detection probability.
- Electron attachment during drift.
- Electron extraction.
- Longitudinal and transverse diffusion.
- Position-dependent S2 amplification.
- Photon counting fluctuations.
- Additive electronic noise.

The S1 signal was modeled as integrated detected
photoelectrons rather than a complete optical waveform.

### 4.2 S2 signal generation

Individual extracted electrons were assigned stochastic
arrival times and transverse positions.

Electroluminescence photon counts were generated
conditionally on these electron properties.

This hierarchical procedure preserves correlations
between photons generated by the same electron.

The spatial response was modeled using a finite array
of 69 photosensor channels with Gaussian response kernels.

The nominal optical kernel width was 25 mm.
The nominal gas-phase temporal width was 0.7 µs.

Transverse electron losses were modeled by removing
electrons whose final transverse positions were outside
the active cylinder.

This endpoint approximation is not a complete
absorbing-boundary transport model.

### 4.3 Energy and position reconstruction

Interaction depth was estimated from the S2 arrival time,
assuming a known interaction time.

Transverse position was reconstructed by fitting the
observed photosensor charge distribution to the expected
single-site response.

Position-dependent S2 gain and electron collection
corrections were applied.

Combined S1 and S2 energy estimators exploited the
anticorrelation between scintillation and ionization.

In the single-site reconstruction study, a provisional
90 mm radial selection produced a Gaussian-equivalent
energy FWHM of approximately 25.5 keV at 1 MeV.

This result was obtained under the simplified response
model and is not an experimental energy resolution.


![Simulated S2 waveforms](figures/figS2_waveform_examples.png)

**Supplementary Figure S2.** Previously simulated
S2 waveforms from the detector-response pilot study.
Each trace is the sum over the 69 modeled photosensor
channels. These examples illustrate pulse morphology
and are not part of the independent classifier
performance estimates.

## 5. Multi-site classification

### 5.1 Temporal classification

S2 pulses were identified from the summed photosensor
waveform using smoothing, peak detection, minimum pulse
area, and valley-depth requirements.

Events containing two or more identified pulses were
classified as multi-site.

Temporal classification alone cannot reliably distinguish
interactions whose S2 pulses overlap.

### 5.2 Joint spatial-temporal classification

For events containing one identified pulse, channel-level
charge and temporal moments were calculated.

A joint statistic measured the association between
photosensor position and photon arrival time relative
to the expected single-site response.

The statistic was calibrated using simulated single-site
controls in reconstructed radial regions.

Empirical p-values were calculated from the calibration
distributions. A joint p-value threshold of 0.025 was used.

The final classifier identified an event as multi-site if:

1. Two or more S2 pulses were identified; or
2. A single pulse failed the joint spatial-temporal test.

The calibration and decision threshold were frozen before
the final independent validation.

## 6. Independent validation

The final transport validation used 20,000 independent
primary gamma rays per source population.

| Outcome | Internal | External |
|---|---:|---:|
| Primary events | 20,000 | 20,000 |
| Zero-energy events | 35.965% | 20.165% |
| Partial-energy events | 21.910% | 27.295% |
| Full-energy events | 42.125% | 52.540% |
| Full-energy event count | 8,425 | 10,508 |
| Exact-single events | 710 | 905 |
| Significant multi-site events | 7,708 | 9,590 |

![Gamma energy deposition](figures/fig01_gamma_energy_deposition.png)

**Figure 1.** Partial-energy deposition spectra and
energy deposition outcomes. The spectra are normalized
to the total number of primary events.

All full-energy events passed the energy-accounting audit.

The final classifier validation included all exact-single
and threshold-only single events, together with a random
sample of 1,500 significant multi-site events from each
population.

A total of 4,635 independent event geometries were
processed through the detector-response and classification
pipeline.

## 7. Classification results

| Metric | Internal | External |
|---|---:|---:|
| Temporal efficiency | 71.20% | 72.80% |
| Combined efficiency | 95.73% | 94.13% |
| Efficiency improvement | 24.53 pp | 21.33 pp |
| Exact-single FPR | 2.39% | 2.54% |
| Adjusted FPR upper bound | 3.81% | 3.79% |
| Threshold-single FPR | 2.93% | 3.59% |

![Classifier performance](figures/fig02_classifier_performance.png)

**Figure 2.** Independent classifier performance.
Error bars represent pointwise 95% exact binomial
confidence intervals.

The combined classifier recovered 368 of 432 internal
and 320 of 408 external multi-site events missed by
temporal classification.

The exact-single false-positive requirement of 5%
was supported simultaneously for both source populations
using Bonferroni-adjusted one-sided confidence bounds.

This requirement was not established simultaneously
for the broader threshold-single definition.

### 7.1 Dependence on interaction separation

![Separation-dependent efficiency](figures/fig03_efficiency_vs_separation.png)

**Figure 3.** Multi-site identification efficiency as a
function of maximum separation between significant
interaction sites.

Classification efficiency exceeded 98% in every
separation bin above 5 mm for both source populations.

Performance decreased substantially for submillimeter
separations.

The median maximum significant site separation among
missed multi-site events was 0.881 mm for internal gamma
rays and 0.599 mm for external gamma rays.

These results describe topology-dependent classification
performance rather than a universal spatial-resolution
limit.

## 8. Fiducial background selection

A fiducial margin was applied to the reconstructed
interaction positions after classification.

The same margin was applied to the radial and axial
boundaries of the cylindrical active volume.

The retained geometric volume fraction is:

    V_fid / V_active = (1 - margin / 100 mm)^3

Multi-site sampling weights were used to estimate
acceptance in the complete full-energy populations.

| Margin | Mass | Internal rejection | External rejection |
|---:|---:|---:|---:|
| 0 mm | 18.22 kg | 87.84% | 86.22% |
| 10 mm | 13.28 kg | 90.18% | 91.44% |
| 20 mm | 9.33 kg | 93.05% | 95.09% |
| 30 mm | 6.25 kg | 95.16% | 97.05% |
| 40 mm | 3.94 kg | 96.92% | 98.40% |
| 50 mm | 2.28 kg | 98.23% | 99.00% |

![Fiducial selection](figures/fig04_fiducial_selection.png)

**Figure 4.** Residual full-energy gamma acceptance
and exact-single retention as functions of fiducial
margin. Shaded regions represent conservative stratified
acceptance intervals.

At a 20 mm margin, the estimated external full-energy
gamma acceptance was 4.912%, with a 95% interval of
3.934% to 6.128%.

The corresponding acceptance per incident external
primary was 2.581%.

The retained geometric detector volume was 51.2%.

This operating point is illustrative. No optimization
against a dark matter signal model was performed.

### 8.1 Residual multi-site contamination

![Residual contamination](figures/fig05_residual_contamination.png)

**Figure 5.** Estimated significant multi-site fraction
among accepted full-energy gamma events.

Despite high overall rejection, unresolved multi-site
events remained present in the accepted population.

At a 20 mm margin, their estimated fractions were
30.70% for internal and 38.40% for external gamma rays.

These fractions are weighted point estimates.
Uncertainty intervals are not shown.

## 9. Systematic and numerical validation

The development program included tests of:

- Interaction-site energy conservation.
- Independent gamma-source sampling.
- Geometric path-length distributions.
- Stochastic detector-response moments.
- Waveform sampling convergence.
- Position-dependent charge reconstruction.
- Electron diffusion and boundary effects.
- Gain and electron lifetime variations.
- Optical response width and electronic noise.
- Frozen classifier performance on independent events.

The systematic studies showed that incorrect optical
response assumptions can substantially degrade
classification performance.

The joint spatial-temporal classifier was retained
as the primary additional classification method because
it demonstrated better robustness than the spatial
goodness-of-fit statistic alone.

The final independent validation preserved the original
classifier calibration without retraining.

## 10. Limitations

This project is a simplified Monte Carlo detector study.

The principal limitations are:

- No experimental detector calibration.
- No complete optical photon transport.
- Prescribed electric field and detector-response parameters.
- Simplified electron boundary-loss treatment.
- Known interaction time assumed for depth reconstruction.
- Gamma classification evaluated primarily at 1 MeV.
- Background rejection evaluated for full-energy events.
- No nuclear-recoil or dark matter signal population.
- No dark matter sensitivity calculation.
- No explicit control of the NEST random generator.
- Limited validation of the response at very low site energies.
- Global false-positive requirements do not establish
  equivalent performance in every detector subregion.

Consequently, the reported results must not be interpreted
as quantitative predictions for XLZD or another
experimental liquid xenon detector.

## 11. Conclusion

A computational pipeline integrating Geant4 particle
transport, ROOT event data, NEST quanta generation,
stochastic detector-response simulation, and Python-based
event reconstruction was developed.

The addition of a joint spatial-temporal statistic
increased multi-site identification efficiency from
approximately 71–73% to 94–96% while maintaining
exact-single false-positive rates below the predefined
5% requirement in independent validation populations.

The results demonstrate the importance of combining
temporal and spatial detector information when identifying
overlapping interaction signals.

The project provides a computational framework for
further investigation of liquid xenon detector response
and background classification.

## Software

- Geant4 11.4.3
- ROOT event data format
- NEST / nestpy 2.1.3
- Python 3.11
- NumPy
- SciPy
- Uproot
- Awkward Array
- Matplotlib

## Supporting numerical data

The numerical data underlying the principal figures
are provided in the tables directory.

- gamma_transport.csv
- partial_energy_spectrum.csv
- classifier_performance.csv
- efficiency_vs_separation.csv
- fiducial_performance.csv

## Appendix A. Mathematical formulation

### A.1 Electron transport

For an interaction at vertical coordinate $z$,
the nominal electron drift time is

$$
t_d=\frac{z_{\mathrm{anode}}-z}{v_d}.
$$

Electron survival and extraction are represented
by the collection probability

$$
P_{\mathrm{collection}}
=\epsilon_{\mathrm{ext}}e^{-t_d/\tau_e}.
$$

The transverse diffusion width per Cartesian
coordinate is

$$
\sigma_T=\sqrt{2D_Tt_d}.
$$

The temporal width due to longitudinal diffusion is

$$
\sigma_{t,L}=\frac{\sqrt{2D_Lt_d}}{v_d}.
$$

Individual electrons are assigned Gaussian
transverse displacements and arrival-time offsets.
Electrons outside the active radius at the end of
drift are removed.

### A.2 S1 detection

The prescribed photon detection probability is

$$
g_1(z)=0.1\left(1+0.2\frac{z}{200\,\mathrm{mm}}\right).
$$

For a NEST photon population $N_\gamma$,
the integrated S1 count is sampled as

$$
S1\sim\mathrm{Binomial}(N_\gamma,g_1(z)).
$$

Electron and photon populations originate from
the same stochastic NEST quanta realization.

### A.3 S2 spatial response

For sensor center $\mathbf{r}_j$, the mean
photoelectron response to an electron arriving
at transverse position $\mathbf{r}$ is

$$
G_j(\mathbf{r})=
\frac{g_{2,0}}{C_0}
\exp\left[
-\frac{|\mathbf{r}-\mathbf{r}_j|^2}
{2\sigma_{\mathrm{opt}}^2}
\right],
$$

where $C_0$ normalizes the summed response
at the detector center to $g_{2,0}$.

The spatial response used for reconstruction
incorporates the expectation over transverse
diffusion and endpoint wall survival.

Finite sensor coverage produces a position-dependent
total S2 response.

Conditional on electron positions and arrival
times, photoelectron counts are sampled from
the corresponding waveform intensity.

The temporal gas response is Gaussian with nominal
standard deviation 0.7 microseconds. Electron arrival
times are discretized on the 50 ns waveform grid.

### A.4 Energy reconstruction

The combined energy estimator is

$$
E_{\mathrm{rec}}
=W\left(\widehat{N}_\gamma+
\widehat{N}_e\right).
$$

The effective work function used in the reconstruction
study is approximately 13.44 eV, derived from the
nominal NEST yields at 1 MeV.

The reconstructed photon and electron populations
include the relevant position-dependent response
and electron collection corrections.

### A.5 Joint space-time statistic

For channel $j$ and waveform time bin $b$,
let $Y_{bj}$ be the measured photoelectron count,
including additive electronic noise.

The channel-level moments within an identified pulse
are

$$
Q_j=\sum_bY_{bj},
$$

$$
M_j=\sum_b(t_b-\bar t)Y_{bj},
$$

$$
U_j=\sum_b(t_b-\bar t)^2Y_{bj}.
$$

Here $\bar t$ is the measured pulse centroid.

Let $A=\sum_jQ_j$ denote the pulse area and let
$p_j$ denote the normalized expected sensor response
at the fitted single-site position.

The expected sensor centroid is

$$
\boldsymbol{\mu}_r=\sum_jp_j\mathbf{r}_j.
$$

Define the centered sensor coordinates

$$
\mathbf{d}_j=\mathbf{r}_j-\boldsymbol{\mu}_r.
$$

The observed space-time moment vector is

$$
\mathbf{c}=\sum_jM_j\mathbf{d}_j.
$$

The measured temporal variance is

$$
s_t^2=\frac{\sum_jU_j}{A}.
$$

The approximate normalization matrix is

$$
\boldsymbol{\Sigma}
=A s_t^2\sum_jp_j\mathbf{d}_j\mathbf{d}_j^{\mathsf T}
+\sigma_M^2\sum_j\mathbf{d}_j\mathbf{d}_j^{\mathsf T},
$$

where $\sigma_M^2$ is the electronic-noise
contribution to the channel first temporal moment
for the realized pulse window.

The joint statistic is

$$
T_{\mathrm{joint}}
=\mathbf{c}^{\mathsf T}
\boldsymbol{\Sigma}^{-1}\mathbf{c}.
$$

This matrix is an approximate statistical
normalization. In particular, it does not explicitly
represent all correlations induced by photons from
the same electron, pulse segmentation, or fitted
centering.

Therefore, the statistic is calibrated empirically
rather than through an assumed chi-square distribution.

### A.6 Empirical classification

For an event in a given reconstructed radial region,
the empirical p-value is

$$
p_{\mathrm{emp}}
=
\frac{
1+\sum_{i=1}^{n_{\mathrm{cal}}}
\mathbf{1}(T_i\geq T_{\mathrm{obs}})
}{
n_{\mathrm{cal}}+1
}.
$$

The reconstructed radial calibration boundaries
are 0, 50, 75, 90, and 100 mm.

The final decision is

$$
\mathrm{MultiSite}
=
(N_{\mathrm{pulse}}\geq2)
\lor
[(N_{\mathrm{pulse}}=1)
\land(p_{\mathrm{emp}}\leq0.025)].
$$

The single-site calibration and decision threshold
were preserved for the independent validation.

### A.7 Stratified population estimates

All threshold-single events were evaluated.
Significant multi-site events were sampled randomly.

The multi-site sampling weight was

$$
w_{\mathrm{multi}}
=
\frac{N_{\mathrm{multi,population}}}
{N_{\mathrm{multi,sample}}}.
$$

All threshold-single events received unit weight.

The estimated full-energy acceptance for a selection
indicator $a_i$ is

$$
\widehat{P}_{\mathrm{accept}}
=
\frac{\sum_iw_i a_i}{\sum_iw_i}.
$$

These estimates account for the unequal sampling
fractions of the two topology populations.

## References

1. S. Agostinelli et al., *Geant4 — a simulation toolkit*,
   Nuclear Instruments and Methods in Physics Research A
   506, 250–303 (2003).
   https://doi.org/10.1016/S0168-9002(03)01368-8

2. J. Allison et al., *Recent developments in Geant4*,
   Nuclear Instruments and Methods in Physics Research A
   835, 186–225 (2016).
   https://doi.org/10.1016/j.nima.2016.06.125

3. R. Brun and F. Rademakers,
   *ROOT — An object oriented data analysis framework*,
   Nuclear Instruments and Methods in Physics Research A
   389, 81–86 (1997).
   https://doi.org/10.1016/S0168-9002(97)00048-X

4. M. Szydagis et al.,
   *NEST: a comprehensive model for scintillation yield
   in liquid xenon*,
   Journal of Instrumentation 6, P10002 (2011).
   https://doi.org/10.1088/1748-0221/6/10/P10002

5. M. Szydagis et al.,
   *A review of NEST models for liquid xenon and an
   exhaustive comparison with other approaches*,
   Frontiers in Detector Science and Technology
   2, 1480975 (published 2025).
   https://doi.org/10.3389/fdest.2024.1480975

6. XLZD Collaboration,
   *The XLZD Design Book: towards the next-generation
   liquid xenon observatory for dark matter and
   neutrino physics*, European Physical Journal C
   85, 1192 (2025).
   https://doi.org/10.1140/epjc/s10052-025-14810-w

