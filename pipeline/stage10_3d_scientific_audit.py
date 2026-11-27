from pathlib import Path
import numpy as np

from scipy.stats import beta, fisher_exact

print("STAGE 10.3d — FINAL SCIENTIFIC AUDIT")

OUT = (
    (Path(__file__).resolve().parents[1] / "work" / "Stage10-ExternalSource-build")
)

MARGINS = np.array([0,5,10,20,30,40,50])
TARGET = 0.05

def upper(k,n,alpha=0.05):

    if n==0:
        return np.nan

    if k==n:
        return 1.0

    return beta.ppf(1-alpha,k+1,n-k)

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

def weighted_interval(accepted,multi,w):

    estimate = (
        w@accepted.astype(float)
    )/w.sum()

    lo = 0.0
    hi = 0.0

    for mask in [multi,~multi]:

        n = mask.sum()
        k = (accepted & mask).sum()

        fraction = w[mask].sum()/w.sum()

        a,b = interval(k,n,alpha=0.025)

        lo += fraction*a
        hi += fraction*b

    return estimate,lo,hi

def audit_bins(
    label,values,edges,eligible,decision
):

    print(f"\n===== {label} =====")

    for a,b in zip(edges[:-1],edges[1:]):

        mask = (
            eligible
            & (values>=a)
            & (values<b)
        )

        n = mask.sum()

        if n==0:
            continue

        k = (mask & decision).sum()

        lo,hi = interval(k,n)

        print(
            f"{a:7.2f}–{b:7.2f} | "
            f"{k:4d}/{n:4d} | "
            f"Rate={100*k/n:7.3f}% | "
            f"95% CI="
            f"[{100*lo:.3f},{100*hi:.3f}]% | "
            f"Upper95={100*upper(k,n):.3f}%"
        )

summary = {}
fiducial_summary = {}

for population in ["internal","external"]:

    print(f"\n{'='*60}")
    print(population.upper())
    print("="*60)

    with np.load(
        OUT/f"stage10_3c2_{population}_topology.npz"
    ) as f:

        topology = {
            k:f[k].copy()
            for k in f.files
        }

    with np.load(
        OUT/f"stage10_3c4_{population}_validation.npz"
    ) as f:

        validation = {
            k:f[k].copy()
            for k in f.files
        }

    # ========================================
    # 1. Dataset and provenance integrity
    # ========================================

    print("\n===== DATASET INTEGRITY =====")

    selected = validation[
        "selected_event_indices"
    ]

    ids = validation["full_event_ids"]

    assert np.array_equal(
        selected,
        topology["selected_event_indices"]
    )

    assert np.array_equal(
        ids,
        topology["full_event_ids"][selected]
    )

    assert len(np.unique(ids))==len(ids)

    assert bool(topology["validation_pass"])

    assert bool(
        topology["original_topology_reproduced"]
    )

    for key in [
        "analysis_complete",
        "independent_geant4_geometries",
        "independent_detector_realizations",
        "original_calibration_preserved"
    ]:

        assert bool(validation[key])

    assert not bool(
        validation["classifier_retrained"]
    )

    assert float(
        validation["joint_alpha"]
    )==0.025

    assert topology["valid_energy"].all()

    print("Event identity: PASS")
    print("Topology integrity: PASS")
    print("Calibration provenance flags: PASS")

    # ========================================
    # 2. Classification integrity
    # ========================================

    records = validation["records"]

    columns = {
        str(name):i
        for i,name in enumerate(
            validation["record_columns"]
        )
    }

    def column(name):
        return records[:,columns[name]]

    triggered = column("triggered").astype(bool)

    pulse_count = column("pulse_count").astype(int)

    temporal = column(
        "temporal_detected"
    ).astype(bool)

    joint = column(
        "joint_detected"
    ).astype(bool)

    combined = column(
        "combined_detected"
    ).astype(bool)

    pvalue = column("joint_pvalue")

    reco_depth = column(
        "reconstructed_boundary_depth_mm"
    )

    exact = validation["exact_single"]
    threshold = validation["threshold_single"]
    multi = validation["true_multi"]

    threshold_only = threshold & ~exact

    for key in [
        "exact_single",
        "threshold_single",
        "true_multi"
    ]:

        assert np.array_equal(
            validation[key],
            topology[key][selected]
        )

    assert np.array_equal(
        temporal,pulse_count>=2
    )

    assert np.array_equal(
        joint,
        (pulse_count==1)&(pvalue<=0.025)
    )

    assert np.array_equal(
        combined,temporal|joint
    )

    assert not np.any(temporal & joint)

    assert np.all(threshold==~multi)

    assert np.all(~exact | threshold)

    usable = triggered & (pulse_count>=1)

    single_like = usable & ~combined

    assert np.array_equal(
        single_like,
        validation["single_like"]
    )

    assert np.isfinite(
        reco_depth[usable]
    ).all()

    assert np.all(
        reco_depth[usable]>=0
    )

    print("\n===== CLASSIFICATION INTEGRITY =====")

    print("Usable events:",usable.sum())
    print("Temporal decision integrity: PASS")
    print("Joint decision integrity: PASS")
    print("Combined decision integrity: PASS")

    # ========================================
    # 3. Statistical requirement
    # ========================================

    print("\n===== FALSE-POSITIVE AUDIT =====")

    for label,mask in [
        ("Exact single",exact),
        ("Threshold single",threshold),
        ("Threshold-only single",threshold_only)
    ]:

        n = mask.sum()
        k = (mask & combined).sum()

        lo,hi = interval(k,n)

        print(
            f"{label:24s} | "
            f"{k}/{n} | "
            f"FPR={100*k/n:.4f}% | "
            f"95% CI="
            f"[{100*lo:.4f},{100*hi:.4f}]% | "
            f"Adjusted upper="
            f"{100*upper(k,n,0.025):.4f}%"
        )

    k = (exact & combined).sum()
    n = exact.sum()

    assert np.isclose(
        upper(k,n),
        validation["fpr_upper_95"]
    )

    adjusted = upper(k,n,0.025)

    assert np.isclose(
        adjusted,
        validation["fpr_upper_adjusted"]
    )

    assert bool(
        validation["fpr_adjusted_certified"]
    )==(adjusted<=TARGET)

    print(
        "Exact-single FPR requirement:",
        "PASS" if adjusted<=TARGET else "FAIL"
    )

    # ========================================
    # 4. Conditional classifier performance
    # ========================================

    xyz = topology["centroid_xyz_mm"][selected]

    radius = np.linalg.norm(
        xyz[:,:2],axis=1
    )

    drift = (100-xyz[:,2])/1.5

    separation = topology[
        "max_separation_mm"
    ][selected]

    multiplicity = topology[
        "multiplicity_10kev"
    ][selected]

    audit_bins(
        "EXACT-SINGLE FPR BY TRUE RADIUS",
        radius,
        [0,25,50,75,90,100.000001],
        exact,
        combined
    )

    audit_bins(
        "EXACT-SINGLE FPR BY DRIFT TIME",
        drift,
        [0,33.333333,66.666667,100,133.333334],
        exact,
        combined
    )

    audit_bins(
        "MULTI-SITE EFFICIENCY BY SEPARATION",
        separation,
        [0,1,5,10,20,40,80,np.inf],
        multi,
        combined
    )

    audit_bins(
        "MULTI-SITE EFFICIENCY BY MULTIPLICITY",
        multiplicity,
        [2,3,4,5,6,7,8,np.inf],
        multi,
        combined
    )

    missed = multi & ~combined

    print("\n===== REMAINING MULTI-SITE EVENTS =====")

    print("Missed events:",missed.sum())

    print(
        "Median maximum significant separation:",
        np.median(separation[missed]),
        "mm"
    )

    print(
        "Separation P10/P50/P90:",
        np.percentile(
            separation[missed],[10,50,90]
        )
    )

    # ========================================
    # 5. Low-energy interaction audit
    # ========================================

    selected_sites = np.isin(
        topology["event_index"],selected
    )

    energies = topology[
        "site_energy_keV"
    ][selected_sites]

    print("\n===== SITE ENERGY DOMAIN =====")

    print("Selected interaction sites:",len(energies))
    print("Minimum site energy:",energies.min(),"keV")

    for limit in [0.1,1.0,10.0]:

        low = energies<limit

        print(
            f"Sites below {limit} keV:",
            low.sum(),
            "| Energy fraction:",
            100*energies[low].sum()/energies.sum(),
            "%"
        )

    # ========================================
    # 6. Sampling-weight integrity
    # ========================================

    w = validation["selection_weights"]

    N = int(validation["full_population_size"])

    N_primary = int(
        validation["primary_population_size"]
    )

    N_multi = topology["true_multi"].sum()

    expected_weight = N_multi/multi.sum()

    assert np.allclose(
        w[multi],expected_weight
    )

    assert np.all(w[~multi]==1)

    assert np.isclose(w.sum(),N)

    assert N==len(topology["full_event_ids"])
    assert N_primary==20000

    print("\n===== SAMPLING INTEGRITY =====")

    print("Weighted population:",w.sum())
    print("Multi-site weight:",expected_weight)
    print("Sampling weights: PASS")

    # ========================================
    # 7. Fiducial rejection reproduction
    # ========================================

    print("\n===== FIDUCIAL AUDIT =====")

    truth_depth = validation[
        "truth_boundary_depth_mm"
    ]

    assert np.array_equal(
        truth_depth,
        topology[
            "min_significant_boundary_depth_mm"
        ][selected]
    )

    saved = validation["fiducial_results"]

    fc = {
        str(name):i
        for i,name in enumerate(
            validation["fiducial_columns"]
        )
    }

    assert np.array_equal(
        saved[:,fc["margin_mm"]],
        MARGINS
    )

    previous_acceptance = 1.0
    results = []

    for j,margin in enumerate(MARGINS):

        reco_fid = (
            usable
            & (reco_depth>=margin-1e-8)
        )

        truth_fid = (
            truth_depth>=margin-1e-8
        )

        accepted = single_like & reco_fid

        estimate,lo,hi = weighted_interval(
            accepted,multi,w
        )

        per_primary = estimate*N/N_primary

        leak = accepted & ~truth_fid

        weighted_accepted = w[accepted].sum()

        weighted_leak = w[leak].sum()

        contamination = (
            w[accepted & multi].sum()
            /weighted_accepted
            if weighted_accepted>0
            else np.nan
        )

        exact_retention = (
            (exact & accepted).sum()
            /exact.sum()
        )

        checks = {
            "accepted_sample_count":
                accepted.sum(),

            "estimated_accepted_population_count":
                weighted_accepted,

            "conditional_acceptance":
                estimate,

            "conditional_ci_lower":
                lo,

            "conditional_ci_upper":
                hi,

            "conditional_rejection":
                1-estimate,

            "acceptance_per_primary":
                per_primary,

            "sample_leakage_count":
                leak.sum(),

            "estimated_population_leakage_count":
                weighted_leak,

            "remaining_multi_fraction":
                contamination
        }

        for key,value in checks.items():

            assert np.isclose(
                saved[j,fc[key]],
                value,
                rtol=1e-10,
                atol=1e-10,
                equal_nan=True
            ),(population,margin,key)

        assert (
            estimate<=previous_acceptance+1e-12
        )

        previous_acceptance = estimate

        volume_fraction = (
            (100-margin)/100
        )**3

        print(
            f"Margin={margin:2d} mm | "
            f"Rejection={100*(1-estimate):7.3f}% | "
            f"Exact-single retention="
            f"{100*exact_retention:7.3f}% | "
            f"Residual multi fraction="
            f"{100*contamination:7.3f}% | "
            f"Leak={leak.sum():3d} | "
            f"Volume={100*volume_fraction:6.2f}%"
        )

        results.append([
            margin,
            estimate,
            per_primary,
            exact_retention,
            contamination,
            weighted_leak,
            volume_fraction
        ])

    print("Saved fiducial results reproduced: PASS")

    fiducial_summary[population] = np.asarray(
        results
    )

    summary[population] = {
        "multi_detected":int((multi&combined).sum()),
        "multi_total":int(multi.sum()),
        "temporal_detected":int((multi&temporal).sum()),
        "exact_fp":int((exact&combined).sum()),
        "exact_total":int(exact.sum()),
        "adjusted_upper":float(adjusted)
    }

# ============================================
# 8. Population comparison
# ============================================

print("\n===== POPULATION COMPARISON =====")

a = summary["internal"]
b = summary["external"]

for label,count_key,total_key in [
    (
        "Combined efficiency",
        "multi_detected",
        "multi_total"
    ),
    (
        "Exact-single FPR",
        "exact_fp",
        "exact_total"
    )
]:

    table = [
        [
            a[count_key],
            a[total_key]-a[count_key]
        ],
        [
            b[count_key],
            b[total_key]-b[count_key]
        ]
    ]

    odds,p = fisher_exact(table)

    print(
        label,
        "| Exploratory Fisher p-value:",p
    )

print("\n===== RELATIVE BACKGROUND ACCEPTANCE =====")

for x,y in zip(
    fiducial_summary["internal"],
    fiducial_summary["external"]
):

    print(
        f"Margin={x[0]:2.0f} mm | "
        f"External/internal conditional="
        f"{y[1]/x[1]:.5f} | "
        f"External/internal per primary="
        f"{y[2]/x[2]:.5f}"
    )

# ============================================
# 9. Final audit summary
# ============================================

certified = all(
    s["adjusted_upper"]<=TARGET
    for s in summary.values()
)

print("\n===== FINAL SCIENTIFIC STATUS =====")

print("Topology reproduction: PASS")
print("Classification integrity: PASS")
print("Sampling-weight integrity: PASS")
print("Fiducial reproduction: PASS")

print(
    "Simultaneous exact-single FPR requirement:",
    "PASS" if certified else "FAIL"
)

print("Classifier retrained: False")
print("Conditional audits: Exploratory")
print("NEST RNG explicitly controlled: False")
print("Experimental detector validation: False")
print("Dark matter sensitivity established: False")

output = OUT/"stage10_3d_scientific_audit.npz"

assert not output.exists(),(
    "Audit output already exists",output
)

np.savez_compressed(
    output,

    populations=["internal","external"],

    summary_columns=[
        "multi_detected",
        "multi_total",
        "temporal_detected",
        "exact_fp",
        "exact_total",
        "adjusted_upper"
    ],

    summary=np.array([
        list(summary[p].values())
        for p in ["internal","external"]
    ]),

    fiducial_columns=[
        "margin_mm",
        "conditional_acceptance",
        "acceptance_per_primary",
        "exact_single_retention",
        "residual_multi_fraction",
        "estimated_leakage_count",
        "volume_fraction"
    ],

    fiducial_results=np.stack([
        fiducial_summary["internal"],
        fiducial_summary["external"]
    ]),

    exact_single_fpr_requirement_supported=certified,

    audit_complete=True
)

print("\nSaved:",output)

print("STAGE 10.3d: SCIENTIFIC AUDIT COMPLETE")
