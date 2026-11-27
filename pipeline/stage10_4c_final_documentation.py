from pathlib import Path
import shutil

import numpy as np
import matplotlib.pyplot as plt

from matplotlib.patches import Circle, Rectangle

print("STAGE 10.4c — FINAL DOCUMENTATION")

BASE = (
    (Path(__file__).resolve().parents[1] / "work" / "Stage8-VolumeSource-build")
)

ROOT = (
    (Path(__file__).resolve().parents[1] / "work" / "Stage10-ExternalSource-build")
)

OUT = ROOT/"publication"
FIG = OUT/"figures"

REPORT = OUT/"TECHNICAL_REPORT.md"

FIG.mkdir(parents=True,exist_ok=True)

assert REPORT.exists()

plt.rcParams.update({
    "font.family":"DejaVu Sans",
    "font.size":11,
    "axes.spines.top":False,
    "axes.spines.right":False,
    "figure.dpi":150,
    "savefig.dpi":300,
    "svg.fonttype":"none"
})

def save(fig,name):

    for extension in ["png","svg"]:

        path = FIG/f"{name}.{extension}"

        fig.savefig(
            path,
            bbox_inches="tight",
            facecolor="white"
        )

        print("Saved:",path.name)

    plt.close(fig)

# ============================================
# SUPPLEMENTARY FIGURE S1
# Detector geometry
# ============================================

with np.load(
    BASE/"stage9_3a_response_map.npz"
) as f:

    sensors = f["sensor_xy_mm"].copy()

assert sensors.shape==(69,2)

fig,axes = plt.subplots(
    1,2,
    figsize=(10.5,5.5),
    constrained_layout=True
)

ax = axes[0]

ax.add_patch(
    Rectangle(
        (-100,-100),200,200,
        facecolor="#DCEEF8",
        edgecolor="#0072B2",
        linewidth=2
    )
)

ax.add_patch(
    Rectangle(
        (-80,-80),160,160,
        fill=False,
        edgecolor="#D55E00",
        linestyle="--",
        linewidth=1.6
    )
)

ax.plot(
    [-100,100],[100,100],
    color="black",
    linewidth=2
)

ax.text(
    0,107,
    "Nominal extraction plane",
    ha="center",
    fontsize=10
)

ax.text(
    0,-55,
    "Liquid xenon\n18.22 kg",
    ha="center",
    va="center",
    fontsize=12
)

# Illustrative interaction locations
sites = np.array([
    [-35,-15],
    [30,30]
])

for x,z in sites:

    ax.scatter(
        x,z,
        s=65,
        color="#D55E00",
        zorder=5
    )

    ax.annotate(
        "",
        xy=(x,98),
        xytext=(x,z+4),
        arrowprops={
            "arrowstyle":"->",
            "color":"#0072B2",
            "linewidth":1.5
        }
    )

ax.text(
    -28,42,
    "Electron\ndrift",
    color="#0072B2",
    fontsize=10
)

ax.text(
    0,-72,
    "20 mm fiducial margin",
    color="#D55E00",
    ha="center",
    fontsize=9
)

ax.set_xlim(-125,125)
ax.set_ylim(-115,125)

ax.set_aspect("equal")
ax.set_xlabel("Transverse coordinate (mm)")
ax.set_ylabel("Vertical coordinate (mm)")
ax.set_title("(a) Active-volume cross-section")

ax = axes[1]

ax.add_patch(
    Circle(
        (0,0),100,
        facecolor="#DCEEF8",
        edgecolor="#0072B2",
        linewidth=2
    )
)

ax.add_patch(
    Circle(
        (0,0),80,
        fill=False,
        color="#D55E00",
        linestyle="--",
        linewidth=1.6
    )
)

ax.scatter(
    sensors[:,0],
    sensors[:,1],
    s=35,
    color="#0072B2",
    edgecolor="white",
    linewidth=0.5,
    label="69 sensor centers"
)

ax.set_xlim(-115,115)
ax.set_ylim(-115,115)

ax.set_aspect("equal")
ax.set_xlabel("x (mm)")
ax.set_ylabel("y (mm)")
ax.set_title("(b) Photosensor response array")

ax.legend(
    loc="upper center",
    bbox_to_anchor=(0.5,-0.13),
    frameon=False
)

fig.suptitle(
    "Simplified liquid xenon detector model",
    fontsize=14
)

save(fig,"figS1_detector_geometry")

# ============================================
# SUPPLEMENTARY FIGURE S2
# Previously simulated S2 waveforms
# ============================================

waveform_file = (
    BASE/"stage9_4c1_multisite_waveforms.npz"
)

assert waveform_file.exists()

with np.load(waveform_file) as f:

    times = f["time_us"].copy()

    waveforms = f[
        "example_waveforms_pe"
    ].copy()

    event_ids = f[
        "example_event_ids"
    ].copy()

    labels = f[
        "example_labels"
    ].copy()

assert waveforms.ndim==3

# Accept either channel/time axis order
if waveforms.shape[1:]==(len(times),69):

    pass

elif waveforms.shape[1:]==(69,len(times)):

    waveforms = waveforms.transpose(0,2,1)

else:

    raise ValueError(
        f"Unexpected waveform shape: "
        f"{waveforms.shape}"
    )

assert len(waveforms)==len(event_ids)
assert len(waveforms)==len(labels)
assert np.isfinite(waveforms).all()

summed = waveforms.sum(axis=2)

fig,axes = plt.subplots(
    len(waveforms),1,
    figsize=(10,2.7*len(waveforms)),
    squeeze=False,
    constrained_layout=True
)

for i,ax in enumerate(axes[:,0]):

    signal = summed[i]

    peak = np.max(signal)

    assert peak>0

    active = np.where(
        signal>0.001*peak
    )[0]

    assert len(active)>0

    ax.plot(
        times,
        signal,
        color="#0072B2",
        linewidth=1.1
    )

    ax.set_xlim(
        max(times[0],times[active[0]]-5),
        min(times[-1],times[active[-1]]+5)
    )

    ax.set_xlabel(
        "Time after interaction (µs)"
    )

    ax.set_ylabel("PE / 50 ns bin")

    label = labels[i]

    if isinstance(label,bytes):

        label = label.decode()

    ax.set_title(
        f"Event {int(event_ids[i])} — "
        f"{label}"
    )

    ax.grid(alpha=0.18)

    print(
        "Waveform:",
        int(event_ids[i]),
        "| Label:",label,
        "| Integrated PE:",signal.sum()
    )

fig.suptitle(
    "Examples of simulated S2 waveforms",
    fontsize=14
)

save(fig,"figS2_waveform_examples")

# ============================================
# UPDATE TECHNICAL REPORT
# ============================================

report = REPORT.read_text()

marker = "## Appendix A. Mathematical formulation"

assert marker not in report,(
    "Report already contains the new appendix"
)

backup = OUT/"TECHNICAL_REPORT_draft_backup.md"

if not backup.exists():

    shutil.copy2(REPORT,backup)

geometry = """
![Detector geometry](figures/figS1_detector_geometry.png)

**Supplementary Figure S1.** Active-volume geometry
and modeled photosensor centers. The interaction
locations and electron drift arrows are illustrative.
The dashed boundary represents a 20 mm fiducial
margin. Gas-phase electroluminescence is modeled
parametrically rather than as an explicit Geant4
gas volume.

"""

anchor = "## 3. Particle transport"

assert report.count(anchor)==1

report = report.replace(
    anchor,
    geometry+anchor
)

waveform_text = """
![Simulated S2 waveforms](figures/figS2_waveform_examples.png)

**Supplementary Figure S2.** Previously simulated
S2 waveforms from the detector-response pilot study.
Each trace is the sum over the 69 modeled photosensor
channels. These examples illustrate pulse morphology
and are not part of the independent classifier
performance estimates.

"""

anchor = "## 5. Multi-site classification"

assert report.count(anchor)==1

report = report.replace(
    anchor,
    waveform_text+anchor
)

# Add references to the relevant sections

report = report.replace(
    "large liquid xenon experiments, including XLZD.",
    "large liquid xenon experiments, including XLZD [6]."
)

report = report.replace(
    "and secondary particle transport.",
    "and secondary particle transport [1,2]."
)

report = report.replace(
    "were recorded in ROOT files.",
    "were recorded in ROOT files [3]."
)

report = report.replace(
    "interaction sites.\n\nThe detector response included:",
    "interaction sites [4,5].\n\n"
    "The detector response included:"
)

# Replace placeholder bibliography

references = """## References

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

"""

assert report.count("## References")==1

report = report.split("## References")[0]

# ============================================
# MATHEMATICAL APPENDIX
# ============================================

appendix = r"""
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

"""

report = (
    report.rstrip()
    +"\n\n"
    +appendix.strip()
    +"\n\n"
    +references
)

REPORT.write_text(report)

# ============================================
# FINAL DOCUMENTATION CHECK
# ============================================

import re

figure_paths = re.findall(
    r"!\[[^\]]*\]\(([^)]+)\)",
    report
)

assert len(figure_paths)==7

for name in figure_paths:

    path = OUT/name

    assert path.exists(),path
    assert path.stat().st_size>0

assert report.count("https://doi.org/")==6

assert marker in report

assert (
    "Formal software citations"
    not in report
)

print("\n===== FINAL STATUS =====")

print("Geometry illustration: COMPLETE")
print("Waveform illustration: COMPLETE")
print("Mathematical appendix: COMPLETE")
print("Scientific references: 6")
print("Report figure links: 7/7")
print("Original report backup: PRESERVED")
print("New detector simulations: 0")
print("Classifier modifications: 0")

print("\nSTAGE 10.4c: COMPLETE")
