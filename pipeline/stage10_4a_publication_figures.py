from pathlib import Path
import csv

import numpy as np
import matplotlib.pyplot as plt

from matplotlib.ticker import PercentFormatter
from scipy.stats import beta

print("STAGE 10.4a — PUBLICATION FIGURES")

ROOT = (
    (Path(__file__).resolve().parents[1] / "work" / "Stage10-ExternalSource-build")
)

OUT = ROOT/"publication"

FIG = OUT/"figures"
DATA = OUT/"tables"

FIG.mkdir(parents=True,exist_ok=True)
DATA.mkdir(parents=True,exist_ok=True)

POPULATIONS = ["internal","external"]

COLORS = {
    "internal":"#0072B2",
    "external":"#D55E00"
}

LABELS = {
    "internal":"Internal gamma",
    "external":"External gamma"
}

plt.rcParams.update({
    "font.family":"DejaVu Sans",
    "font.size":11,
    "axes.labelsize":11,
    "axes.titlesize":12,
    "axes.spines.top":False,
    "axes.spines.right":False,
    "axes.grid":True,
    "grid.alpha":0.18,
    "grid.linewidth":0.7,
    "legend.frameon":False,
    "figure.dpi":150,
    "savefig.dpi":300,
    "svg.fonttype":"none"
})

def load(path):

    with np.load(path) as f:

        return {
            key:f[key].copy()
            for key in f.files
        }

def interval(k,n,alpha=0.05):

    lo = (
        0.0 if k==0
        else beta.ppf(alpha/2,k,n-k+1)
    )

    hi = (
        1.0 if k==n
        else beta.ppf(1-alpha/2,k+1,n-k)
    )

    return lo,hi

def upper(k,n,alpha=0.05):

    return (
        1.0 if k==n
        else beta.ppf(1-alpha,k+1,n-k)
    )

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

def table(name,columns,rows):

    path = DATA/f"{name}.csv"

    with path.open("w",newline="") as f:

        writer = csv.writer(f)

        writer.writerow(columns)
        writer.writerows(rows)

    print("Saved:",path.name)

def percent(ax):

    ax.yaxis.set_major_formatter(
        PercentFormatter(xmax=100)
    )

# ============================================
# 1. Load and verify validated datasets
# ============================================

audit = load(
    ROOT/"stage10_3d_scientific_audit.npz"
)

assert bool(audit["audit_complete"])

assert bool(
    audit["exact_single_fpr_requirement_supported"]
)

transport = load(
    ROOT/"stage10_3a_transport"
    /"stage10_3a_validation.npz"
)

assert bool(transport["analysis_complete"])

assert not bool(
    transport["transport_review_required"]
)

assert not bool(
    transport["geometry_review_required"]
)

datasets = {}

for population in POPULATIONS:

    topology = load(
        ROOT
        /f"stage10_3c2_{population}_topology.npz"
    )

    validation = load(
        ROOT
        /f"stage10_3c4_{population}_validation.npz"
    )

    assert bool(topology["validation_pass"])

    assert bool(
        validation["analysis_complete"]
    )

    assert bool(
        validation["fpr_adjusted_certified"]
    )

    assert not bool(
        validation["classifier_retrained"]
    )

    selected = validation[
        "selected_event_indices"
    ]

    assert np.array_equal(
        validation["full_event_ids"],
        topology["full_event_ids"][selected]
    )

    records = validation["records"]

    columns = {
        str(name):i
        for i,name in enumerate(
            validation["record_columns"]
        )
    }

    datasets[population] = {

        "topology":topology,

        "validation":validation,

        "selected":selected,

        "temporal":records[
            :,columns["temporal_detected"]
        ].astype(bool),

        "combined":records[
            :,columns["combined_detected"]
        ].astype(bool),

        "multi":validation["true_multi"],

        "exact":validation["exact_single"],

        "threshold":validation["threshold_single"]
    }

print("Validated input datasets: PASS")

# ============================================
# FIGURE 1
# Gamma energy deposition
# ============================================

fig,axes = plt.subplots(
    1,2,
    figsize=(11,4.4),
    constrained_layout=True
)

ax = axes[0]

bins = np.linspace(0,1000,101)

transport_rows = []
spectrum_rows = []

for j,population in enumerate(POPULATIONS):

    energy = (
        transport[f"{population}_energy_MeV"]
        *1000
    )

    N = len(energy)

    assert N==20000

    zero = energy<=1e-6

    full = np.abs(
        energy-1000
    )<=0.1

    partial = ~zero & ~full

    assert (
        zero.sum()+partial.sum()+full.sum()
    )==N

    histogram,_ = np.histogram(
        energy[partial],
        bins=bins
    )

    ax.stairs(
        100*histogram/N,
        bins,
        color=COLORS[population],
        linewidth=1.6,
        label=LABELS[population]
    )

    for left,right,count in zip(
        bins[:-1],
        bins[1:],
        histogram
    ):

        spectrum_rows.append([
            population,
            left,
            right,
            int(count),
            count/N
        ])

    fractions = np.array([
        zero.mean(),
        partial.mean(),
        full.mean()
    ])

    axes[1].bar(
        np.arange(3)+(j-0.5)*0.34,
        100*fractions,
        width=0.34,
        color=COLORS[population],
        label=LABELS[population]
    )

    for category,mask in zip(
        ["Zero","Partial","Full"],
        [zero,partial,full]
    ):

        k = int(mask.sum())

        lo,hi = interval(k,N)

        transport_rows.append([
            population,
            category,
            k,N,k/N,lo,hi
        ])

    expected_full = len(
        datasets[population]["topology"][
            "full_event_ids"
        ]
    )

    assert full.sum()==expected_full

ax.set_xlabel("Deposited energy (keV)")
ax.set_ylabel("Primary events per 10 keV bin (%)")
ax.set_title("(a) Partial-energy spectrum")
ax.set_xlim(0,1000)
ax.legend()

axes[1].set_xticks(
    np.arange(3),
    ["Zero","Partial","Full"]
)

axes[1].set_ylabel("Primary events")
axes[1].set_title("(b) Energy deposition outcomes")

percent(axes[1])

axes[1].legend()

fig.suptitle(
    "Energy deposition of 1 MeV gamma rays",
    fontsize=14
)

save(fig,"fig01_gamma_energy_deposition")

table(
    "gamma_transport",
    [
        "population","category",
        "count","total","fraction",
        "ci_lower","ci_upper"
    ],
    transport_rows
)

table(
    "partial_energy_spectrum",
    [
        "population",
        "bin_lower_keV","bin_upper_keV",
        "count","fraction_per_primary"
    ],
    spectrum_rows
)

# ============================================
# FIGURE 2
# Classifier performance
# ============================================

fig,axes = plt.subplots(
    1,2,
    figsize=(10.5,4.6),
    constrained_layout=True
)

performance_rows = []

for j,population in enumerate(POPULATIONS):

    d = datasets[population]

    color = COLORS[population]

    for x,method,decision in [
        (0,"Temporal",d["temporal"]),
        (1,"Combined",d["combined"])
    ]:

        mask = d["multi"]

        n = int(mask.sum())
        k = int((mask&decision).sum())

        rate = k/n

        lo,hi = interval(k,n)

        axes[0].errorbar(
            x+(j-0.5)*0.16,
            100*rate,
            yerr=[
                [100*(rate-lo)],
                [100*(hi-rate)]
            ],
            fmt="o",
            color=color,
            capsize=4,
            markersize=7,
            label=(
                LABELS[population]
                if x==0 else None
            )
        )

        performance_rows.append([
            population,
            method,
            "multi_site_efficiency",
            k,n,rate,lo,hi,
            np.nan
        ])

    for x,category,mask in [
        (0,"exact_single",d["exact"]),
        (1,"threshold_single",d["threshold"])
    ]:

        n = int(mask.sum())

        k = int(
            (mask&d["combined"]).sum()
        )

        rate = k/n

        lo,hi = interval(k,n)

        axes[1].errorbar(
            x+(j-0.5)*0.16,
            100*rate,
            yerr=[
                [100*(rate-lo)],
                [100*(hi-rate)]
            ],
            fmt="o",
            color=color,
            capsize=4,
            markersize=7,
            label=(
                LABELS[population]
                if x==0 else None
            )
        )

        performance_rows.append([
            population,
            "Combined",
            category+"_fpr",
            k,n,rate,lo,hi,
            upper(k,n,0.025)
        ])

axes[0].set_xticks(
    [0,1],["Temporal","Combined"]
)

axes[0].set_xlim(-0.45,1.45)
axes[0].set_ylim(0,105)

axes[0].set_ylabel(
    "Multi-site identification efficiency"
)

axes[0].set_title("(a) Classification efficiency")

percent(axes[0])

axes[0].legend(loc="lower right")

axes[1].axhline(
    5,
    linestyle="--",
    color="black",
    linewidth=1,
    label="Exact-single FPR target"
)

axes[1].set_xticks(
    [0,1],
    ["Exact single","Threshold single"]
)

axes[1].set_xlim(-0.45,1.45)
axes[1].set_ylim(0,7)

axes[1].set_ylabel("False-positive rate")
axes[1].set_title("(b) Single-site classification")

percent(axes[1])

axes[1].legend(fontsize=9)

fig.suptitle(
    "Independent classifier validation",
    fontsize=14
)

save(fig,"fig02_classifier_performance")

table(
    "classifier_performance",
    [
        "population","method","metric",
        "count","total","fraction",
        "ci_lower","ci_upper",
        "adjusted_one_sided_upper"
    ],
    performance_rows
)

# ============================================
# FIGURE 3
# Efficiency versus interaction separation
# ============================================

fig,ax = plt.subplots(
    figsize=(9,5),
    constrained_layout=True
)

edges = np.array([
    0,1,5,10,20,40,80,np.inf
])

labels = [
    "0–1","1–5","5–10",
    "10–20","20–40","40–80","≥80"
]

separation_rows = []

for j,population in enumerate(POPULATIONS):

    d = datasets[population]

    separation = d["topology"][
        "max_separation_mm"
    ][d["selected"]]

    counts = []
    rates = []
    lowers = []
    uppers = []

    for a,b in zip(edges[:-1],edges[1:]):

        mask = (
            d["multi"]
            &(separation>=a)
            &(separation<b)
        )

        n = int(mask.sum())

        k = int(
            (mask&d["combined"]).sum()
        )

        assert n>0

        rate = k/n

        lo,hi = interval(k,n)

        counts.append(n)
        rates.append(rate)
        lowers.append(lo)
        uppers.append(hi)

        separation_rows.append([
            population,
            a,b,k,n,rate,lo,hi
        ])

    assert sum(counts)==1500

    rates = np.asarray(rates)
    lowers = np.asarray(lowers)
    uppers = np.asarray(uppers)

    ax.errorbar(
        np.arange(len(labels))
        +(j-0.5)*0.18,
        100*rates,
        yerr=100*np.stack([
            rates-lowers,
            uppers-rates
        ]),
        fmt="o",
        markersize=6,
        capsize=3,
        color=COLORS[population],
        label=LABELS[population]
    )

ax.set_xticks(
    np.arange(len(labels)),labels
)

ax.set_xlabel(
    "Maximum significant site separation (mm)"
)

ax.set_ylabel(
    "Multi-site identification efficiency"
)

ax.set_ylim(0,105)

percent(ax)

ax.set_title(
    "Classification efficiency versus interaction separation"
)

ax.legend(loc="lower right")

save(fig,"fig03_efficiency_vs_separation")

table(
    "efficiency_vs_separation",
    [
        "population",
        "separation_lower_mm",
        "separation_upper_mm",
        "detected","total","fraction",
        "ci_lower","ci_upper"
    ],
    separation_rows
)

# ============================================
# FIGURE 4
# Fiducial rejection and detector volume
# ============================================

fig,axes = plt.subplots(
    1,2,
    figsize=(11,4.6),
    constrained_layout=True
)

fiducial_rows = []

for j,population in enumerate(POPULATIONS):

    d = datasets[population]

    validation = d["validation"]

    f = validation["fiducial_results"]

    columns = {
        str(name):i
        for i,name in enumerate(
            validation["fiducial_columns"]
        )
    }

    def get(name):

        return f[:,columns[name]]

    margin = get("margin_mm")

    acceptance = get("conditional_acceptance")

    lo = get("conditional_ci_lower")
    hi = get("conditional_ci_upper")

    per_primary = get("acceptance_per_primary")

    rejection = 1-acceptance

    color = COLORS[population]

    axes[0].plot(
        margin,
        100*acceptance,
        marker="o",
        color=color,
        label=LABELS[population]
    )

    axes[0].fill_between(
        margin,
        100*lo,
        100*hi,
        color=color,
        alpha=0.14
    )

    a = audit["fiducial_results"][j]

    assert np.allclose(a[:,0],margin)

    assert np.allclose(a[:,1],acceptance)

    exact_retention = a[:,3]

    volume_fraction = a[:,6]

    axes[1].plot(
        margin,
        100*exact_retention,
        marker="o",
        color=color,
        label=LABELS[population]
    )

    for i,m in enumerate(margin):

        fiducial_rows.append([
            population,
            m,
            acceptance[i],
            lo[i],
            hi[i],
            rejection[i],
            per_primary[i],
            exact_retention[i],
            a[i,4],
            a[i,5],
            volume_fraction[i],
            18.2212*volume_fraction[i]
        ])

axes[1].plot(
    margin,
    100*volume_fraction,
    color="black",
    linestyle="--",
    label="Geometric volume"
)

axes[0].set_yscale("log")

axes[0].set_xlabel("Fiducial margin (mm)")
axes[0].set_ylabel("Accepted full-energy events (%)")
axes[0].set_title("(a) Residual gamma acceptance")

axes[0].legend()

axes[1].set_xlabel("Fiducial margin (mm)")
axes[1].set_ylabel("Retained fraction")
axes[1].set_title("(b) Exact-single retention")

axes[1].set_ylim(0,105)

percent(axes[1])

axes[1].legend()

fig.suptitle(
    "Combined classification and fiducial selection",
    fontsize=14
)

save(fig,"fig04_fiducial_selection")

table(
    "fiducial_performance",
    [
        "population","margin_mm",
        "conditional_acceptance",
        "acceptance_ci_lower",
        "acceptance_ci_upper",
        "conditional_rejection",
        "acceptance_per_primary",
        "exact_single_retention",
        "residual_multi_fraction",
        "estimated_leakage_count",
        "volume_fraction",
        "fiducial_mass_kg"
    ],
    fiducial_rows
)

# ============================================
# FIGURE 5
# Composition of accepted events
# ============================================

fig,ax = plt.subplots(
    figsize=(9,4.8),
    constrained_layout=True
)

for j,population in enumerate(POPULATIONS):

    a = audit["fiducial_results"][j]

    margin = a[:,0]

    residual_multi = a[:,4]

    ax.plot(
        margin,
        100*residual_multi,
        marker="o",
        linewidth=1.8,
        color=COLORS[population],
        label=LABELS[population]
    )

ax.set_xlabel("Fiducial margin (mm)")

ax.set_ylabel(
    "Multi-site fraction among accepted events"
)

ax.set_ylim(0,100)

percent(ax)

ax.set_title(
    "Residual multi-site contamination"
)

ax.legend()

save(fig,"fig05_residual_contamination")

# ============================================
# 6. Publication notes
# ============================================

notes = """Publication figure definitions

All results are simulated.

Source populations:
- Internal: uniform LXe volume, isotropic directions.
- External: isotropic incident surface flux.
- Primary energy: 1 MeV gamma rays.
- Independent transport: 20,000 primaries per population.

Classifier:
- Temporal pulse separation OR joint space-time statistic.
- Frozen empirical calibration.
- Joint p-value threshold: 0.025.
- No retraining on independent validation geometries.

Topology:
- Significant interaction threshold: 10 keV.
- Exact single: one reconstructed truth interaction site.
- Threshold single: one significant interaction site.
- Separation: maximum distance between significant sites.

Statistical conventions:
- Classification error bars: pointwise 95% exact
  Clopper-Pearson confidence intervals.
- Exact-single FPR requirement: Bonferroni-adjusted
  one-sided confidence bounds for two populations.
- Fiducial acceptance bands: conservative stratified
  intervals conditional on observed population composition.
- Fiducial bands are not simultaneous across margins.
- Residual contamination: weighted point estimates.

Limitations:
- No experimental detector calibration.
- No nuclear-recoil or dark matter signal model.
- Background rejection is conditional on full-energy
  deposition unless explicitly stated per primary.
- Geometric volume retention is not signal efficiency.
- NEST random generator is not explicitly seeded.
- Detector geometry and optical response are simplified.
- No claim of quantitative XLZD detector performance.
"""

(OUT/"figure_notes.txt").write_text(notes)

# ============================================
# 7. Final output audit
# ============================================

expected_figures = [
    "fig01_gamma_energy_deposition",
    "fig02_classifier_performance",
    "fig03_efficiency_vs_separation",
    "fig04_fiducial_selection",
    "fig05_residual_contamination"
]

for name in expected_figures:

    for extension in ["png","svg"]:

        path = FIG/f"{name}.{extension}"

        assert path.exists()
        assert path.stat().st_size>0

expected_tables = [
    "gamma_transport",
    "partial_energy_spectrum",
    "classifier_performance",
    "efficiency_vs_separation",
    "fiducial_performance"
]

for name in expected_tables:

    path = DATA/f"{name}.csv"

    assert path.exists()
    assert path.stat().st_size>0

print("\n===== FINAL STATUS =====")

print("Validated inputs: PASS")
print("Figures generated: 5")
print("Figure files generated: 10")
print("Numerical tables generated: 5")
print("New detector simulations: 0")
print("Classifier modifications: 0")

print("\nPublication directory:",OUT)

print("STAGE 10.4a: COMPLETE")
