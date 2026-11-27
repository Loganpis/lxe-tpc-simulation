from pathlib import Path
import sys
import time

import numpy as np
import nestpy

from scipy.ndimage import gaussian_filter1d
from scipy.signal import find_peaks
from scipy.optimize import minimize
from scipy.special import roots_legendre
from scipy.stats import beta

START = time.monotonic()

PROJECTS = (Path(__file__).resolve().parents[1] / "work")
BASE = PROJECTS/"Stage8-VolumeSource-build"
OUT = PROJECTS/"Stage10-ExternalSource-build"

R = 100.0
H = 100.0

DENSITY = 2.9
FIELD = 500.0

G2 = 20.0
WIDTH = 25.0

DRIFT_V = 1.5
LIFETIME = 500.0
EXTRACTION = 0.95

DL = 0.0025
DT = 0.008

GAS_SIGMA = 0.7
NOISE = 0.2
SAMPLE = 0.05

MAX_DRIFT = 200/DRIFT_V

JOINT_ALPHA = 0.025
TARGET_FPR = 0.05

SEED = 10352026

MARGINS = np.array([
    0,5,10,20,30,40,50
],dtype=float)

# ============================================
# 1. Load frozen classifier calibration
# ============================================

with np.load(
    BASE/"stage9_5a_classifier_features.npz"
) as f:

    sensors = f["sensor_xy_mm"].copy()
    times = f["time_us"].copy()

    old_events = f["event_records"].copy()
    old_pulses = f["pulse_records"].copy()
    old_moments = f["channel_moments"].copy()

    old_noise_cov = (
        f["electronic_noise_moment_covariance"].copy()
    )

    old_candidates = (
        f["classifier_candidate"].astype(bool)
    )

    old_temporal = (
        f["temporal_detected"].astype(bool)
    )

    TRIGGER = float(f["trigger_threshold_pe"])

    MIN_AREA = float(f["pulse_min_area_pe"])
    MIN_HEIGHT = float(f["pulse_min_height_pe"])

    MIN_PROMINENCE = float(
        f["pulse_min_prominence_pe"]
    )

    MIN_SEPARATION = float(
        f["pulse_min_separation_us"]
    )

    MIN_VALLEY = float(
        f["pulse_min_valley_depth"]
    )

    HALF_WINDOW = float(
        f["pulse_window_half_width_us"]
    )

with np.load(
    BASE/"stage9_5b_classifier_calibration.npz"
) as f:

    old_scores = f["classifier_scores"].copy()
    old_pvalues = f["empirical_pvalues"].copy()

    old_joint = f["joint_detected"].astype(bool)

    old_bins = f["radial_bin"].copy()

    radial_edges = f["radial_edges_mm"].copy()

    cal_mask = f["calibration_mask"].astype(bool)

assert len(sensors)==69

assert np.allclose(
    np.diff(times),SAMPLE
)

references = [
    np.sort(
        old_scores[
            cal_mask & (old_bins==b),1
        ]
    )
    for b in range(len(radial_edges)-1)
]

assert [len(r) for r in references]==[
    257,304,250,189
]

assert all(
    np.isfinite(r).all()
    for r in references
)

K = len(sensors)
T = len(times)

NORMALIZATION = np.exp(
    -np.sum(sensors**2,axis=1)
    /(2*WIDTH**2)
).sum()

TRIGGER_BINS = round(2.0/SAMPLE)

PAD = int(np.ceil(
    8*GAS_SIGMA/SAMPLE
))

# ============================================
# 2. Position-dependent detector response
# ============================================

nodes,weights = roots_legendre(128)

angles = np.concatenate([
    np.pi/4*(nodes+1),
    np.pi/2+np.pi/4*(nodes+1)
])

angular_weights = np.tile(weights/4,2)
cos_angles = np.cos(angles)

def disk_probability(radius,sigma):

    radius = np.asarray(radius,dtype=float)

    result = np.ones_like(radius)

    if sigma<=0:
        return result

    mask = R-radius<8*sigma

    if not mask.any():
        return result

    r = radius[mask,None]

    remaining = np.maximum(R*R-r*r,0)

    projection = r*cos_angles[None,:]

    root = np.sqrt(
        remaining+projection**2
    )

    distance = np.where(
        projection>=0,
        remaining/np.maximum(
            root+projection,1e-300
        ),
        root-projection
    )

    probability = (
        -np.expm1(
            -distance**2/(2*sigma**2)
        )
    ) @ angular_weights

    result[mask] = np.clip(
        probability,0,1
    )

    return result

def response(xy,drift):

    optical_var = WIDTH**2
    diffusion_var = 2*DT*drift

    combined_var = optical_var+diffusion_var

    d2 = np.sum(
        (sensors-xy)**2,axis=1
    )

    free_gain = (
        G2/NORMALIZATION
        *optical_var/combined_var
        *np.exp(-d2/(2*combined_var))
    )

    if diffusion_var<=0:
        return free_gain

    posterior_xy = (
        optical_var*xy
        +diffusion_var*sensors
    )/combined_var

    posterior_sigma = np.sqrt(
        optical_var*diffusion_var
        /combined_var
    )

    survival = disk_probability(
        np.linalg.norm(
            posterior_xy,axis=1
        ),
        posterior_sigma
    )

    return free_gain*survival

def probabilities(xy,drift):

    gain = response(xy,drift)

    return gain/gain.sum()

# ============================================
# 3. Frozen position fit and joint statistic
# ============================================

def fit_xy(Q,drift,noise_variance):

    area = Q.sum()

    assert area>0

    positive = np.maximum(Q,0)

    initial_xy = (
        positive@sensors/positive.sum()
    )

    initial = [
        min(np.linalg.norm(initial_xy)/R,1.0),
        np.arctan2(initial_xy[1],initial_xy[0])
    ]

    def xy_from_parameters(parameters):

        radius,phi = parameters

        return R*radius*np.array([
            np.cos(phi),np.sin(phi)
        ])

    def objective(parameters):

        xy = xy_from_parameters(parameters)

        expected = area*probabilities(
            xy,drift
        )

        return np.mean(
            (Q-expected)**2
            /(expected+noise_variance)
        )

    bounds = [(0,1),(None,None)]

    result = minimize(
        objective,
        initial,
        method="L-BFGS-B",
        bounds=bounds,
        options=dict(
            maxiter=200,
            ftol=1e-12,
            gtol=1e-6
        )
    )

    if not result.success:

        result = minimize(
            objective,
            result.x,
            method="Powell",
            bounds=bounds,
            options=dict(
                maxiter=300,
                xtol=1e-9,
                ftol=1e-10
            )
        )

    if not result.success:

        raise RuntimeError(
            "Position reconstruction failed"
        )

    return xy_from_parameters(result.x)

def joint_statistic(moments,noise_cov,drift):

    Q,M,U = moments

    area = Q.sum()

    xy = fit_xy(
        Q,drift,noise_cov[0,0]
    )

    p = probabilities(xy,drift)

    temporal_variance = U.sum()/area

    centered = sensors-p@sensors

    spatial_covariance = (
        centered.T@(p[:,None]*centered)
    )

    observed = M@centered

    covariance = (
        area*temporal_variance
        *spatial_covariance
        +noise_cov[1,1]
        *centered.T@centered
    )

    score = float(
        observed@np.linalg.solve(
            covariance,observed
        )
    )

    radius = np.linalg.norm(xy)

    radial_bin = np.searchsorted(
        radial_edges[1:-1],
        radius,
        side="right"
    )

    ref = references[radial_bin]

    greater_equal = len(ref)-np.searchsorted(
        ref,score,side="left"
    )

    pvalue = (
        1+greater_equal
    )/(len(ref)+1)

    return score,pvalue,xy

# ============================================
# 4. Frozen classifier implementation audit
# ============================================

def audit_classifier():

    print("\n===== FROZEN CLASSIFIER AUDIT =====")

    counts = np.bincount(
        old_pulses[:,0].astype(int),
        minlength=len(old_events)
    )

    assert np.array_equal(
        counts==1,old_candidates
    )

    assert np.array_equal(
        counts>=2,old_temporal
    )

    rows = np.flatnonzero(
        old_candidates & ~cal_mask
    )

    pulse_lookup = {
        int(row[0]):k
        for k,row in enumerate(old_pulses)
        if old_candidates[int(row[0])]
    }

    score_errors = []
    pvalue_errors = []
    disagreements = 0

    for event_row in rows:

        k = pulse_lookup[event_row]

        drift = np.clip(
            old_pulses[k,5],0,MAX_DRIFT
        )

        score,pvalue,xy = joint_statistic(
            old_moments[k],
            old_noise_cov[k],
            drift
        )

        previous = old_scores[event_row,1]

        score_errors.append(
            abs(score-previous)
            /max(abs(previous),1.0)
        )

        pvalue_errors.append(
            abs(
                pvalue-old_pvalues[event_row,1]
            )
        )

        disagreements += int(
            (pvalue<=JOINT_ALPHA)
            !=old_joint[event_row]
        )

    print("Audited candidates:",len(rows))

    print(
        "Maximum normalized score difference:",
        max(score_errors)
    )

    print(
        "Maximum p-value difference:",
        max(pvalue_errors)
    )

    print("Decision disagreements:",disagreements)

    assert len(rows)==1711
    assert disagreements==0
    assert max(score_errors)<1e-3
    assert max(pvalue_errors)<1e-12

    print("Frozen classifier audit: PASS")

# ============================================
# 5. NEST ionization and electron transport
# ============================================

def generate_waveform(
    positions,energies,rng,calc
):

    signal = np.zeros((T,K),dtype=float)

    extracted_total = 0
    surviving_total = 0

    for xyz,energy in zip(positions,energies):

        drift = np.clip(
            (H-xyz[2])/DRIFT_V,
            0,MAX_DRIFT
        )

        yields = calc.GetYields(
            nestpy.interactions.beta,
            float(energy),
            DENSITY,
            FIELD
        )

        quanta = calc.GetQuanta(yields)

        collection = (
            EXTRACTION*np.exp(-drift/LIFETIME)
        )

        n = int(
            rng.binomial(
                int(quanta.electrons),
                collection
            )
        )

        extracted_total += n

        if n==0:
            continue

        xy = (
            xyz[:2]
            +np.sqrt(2*DT*drift)
            *rng.standard_normal((n,2))
        )

        arrival = (
            drift
            +np.sqrt(
                2*DL*drift/DRIFT_V**2
            )
            *rng.standard_normal(n)
        )

        alive = np.sum(
            xy**2,axis=1
        )<=R**2

        xy = xy[alive]
        arrival = arrival[alive]

        surviving_total += len(xy)

        if len(xy)==0:
            continue

        bins = np.rint(
            (arrival-times[0])/SAMPLE
        ).astype(int)

        lo = max(
            int(bins.min())-PAD,0
        )

        hi = min(
            int(bins.max())+PAD+1,T
        )

        assert bins.min()>=lo
        assert bins.max()<hi

        arrival_gain = np.zeros(
            (hi-lo,K),dtype=float
        )

        for a in range(0,len(xy),2048):

            b = min(a+2048,len(xy))

            d2 = np.sum(
                (
                    xy[a:b,None,:]
                    -sensors[None,:,:]
                )**2,
                axis=2
            )

            means = (
                G2/NORMALIZATION
                *np.exp(-d2/(2*WIDTH**2))
            )

            np.add.at(
                arrival_gain,
                bins[a:b]-lo,
                means
            )

        intensity = gaussian_filter1d(
            arrival_gain,
            sigma=GAS_SIGMA/SAMPLE,
            axis=0,
            mode="constant",
            truncate=8.0
        )

        assert np.isclose(
            intensity.sum(),
            arrival_gain.sum(),
            rtol=1e-7
        )

        signal[lo:hi] += rng.poisson(
            intensity
        )

    waveform = (
        signal
        +rng.normal(
            0,NOISE,size=signal.shape
        )
    )

    return (
        waveform,
        extracted_total,
        surviving_total
    )

# ============================================
# 6. Frozen pulse finder
# ============================================

def find_s2_pulses(waveform):

    summed = waveform.sum(axis=1)

    cumulative = np.concatenate([
        [0.0],np.cumsum(summed)
    ])

    trigger_statistic = np.max(
        cumulative[TRIGGER_BINS:]
        -cumulative[:-TRIGGER_BINS]
    )

    triggered = trigger_statistic>TRIGGER

    if not triggered:
        return False,[]

    smooth = gaussian_filter1d(
        summed,
        sigma=0.15/SAMPLE,
        mode="constant"
    )

    peaks = list(
        find_peaks(
            smooth,
            height=MIN_HEIGHT,
            prominence=MIN_PROMINENCE,
            distance=max(
                1,round(MIN_SEPARATION/SAMPLE)
            )
        )[0]
    )

    changed = True

    while changed and len(peaks)>1:

        changed = False

        for j in range(len(peaks)-1):

            a,b = peaks[j:j+2]

            valley = smooth[a:b+1].min()

            smaller = min(
                smooth[a],smooth[b]
            )

            depth = (
                smaller-valley
            )/smaller

            if depth<MIN_VALLEY:

                remove = (
                    j if smooth[a]<smooth[b]
                    else j+1
                )

                peaks.pop(remove)

                changed = True
                break

    valleys = [
        a+int(np.argmin(smooth[a:b+1]))
        for a,b in zip(peaks[:-1],peaks[1:])
    ]

    half = round(HALF_WINDOW/SAMPLE)

    pulses = []

    for j,peak in enumerate(peaks):

        a = max(0,peak-half)
        b = min(T,peak+half+1)

        if j>0:
            a = max(a,valleys[j-1]+1)

        if j<len(valleys):
            b = min(b,valleys[j]+1)

        if b<=a:
            continue

        area = summed[a:b].sum()

        if area<MIN_AREA:
            continue

        centroid = (
            times[a:b]@summed[a:b]
        )/area

        relative = times[a:b]-centroid

        basis = np.stack([
            np.ones(b-a),
            relative,
            relative**2
        ])

        moments = basis@waveform[a:b]

        noise_cov = (
            NOISE**2*basis@basis.T
        )

        pulses.append((
            centroid,moments,noise_cov
        ))

    return triggered,pulses

def audit_pulse_finder():

    print("\n===== PULSE FINDER SANITY TEST =====")

    empty = np.zeros((T,K))

    p = probabilities(
        np.array([0.0,0.0]),60.0
    )

    def pulse(t):

        profile = np.exp(
            -0.5*((times-t)/GAS_SIGMA)**2
        )

        profile /= profile.sum()

        return (
            400000*profile[:,None]*p[None,:]
        )

    cases = [
        ("empty",empty,0),
        ("single",pulse(60),1),
        ("separated",pulse(60)+pulse(65),2)
    ]

    for label,waveform,expected in cases:

        triggered,pulses = find_s2_pulses(
            waveform
        )

        print(
            label,
            "| Expected:",expected,
            "| Detected:",len(pulses)
        )

        assert len(pulses)==expected

        assert triggered==(expected>0)

    print("Pulse finder sanity test: PASS")

# ============================================
# 7. Event classification and reconstruction
# ============================================

COLUMNS = [
    "triggered",
    "pulse_count",
    "temporal_detected",
    "joint_detected",
    "combined_detected",
    "joint_score",
    "joint_pvalue",
    "reconstructed_boundary_depth_mm"
]

def analyze_event(waveform):

    triggered,pulses = find_s2_pulses(
        waveform
    )

    count = len(pulses)

    temporal = count>=2

    joint = False
    score = np.nan
    pvalue = np.nan

    reconstructed = []

    for centroid,moments,noise_cov in pulses:

        drift = np.clip(
            centroid,0,MAX_DRIFT
        )

        if count==1:

            score,pvalue,xy = joint_statistic(
                moments,noise_cov,drift
            )

            joint = pvalue<=JOINT_ALPHA

        else:

            xy = fit_xy(
                moments[0],
                drift,
                noise_cov[0,0]
            )

        z = H-DRIFT_V*drift

        reconstructed.append([
            xy[0],xy[1],z
        ])

    if reconstructed:

        xyz = np.asarray(reconstructed)

        min_depth = np.min(
            np.minimum(
                R-np.linalg.norm(
                    xyz[:,:2],axis=1
                ),
                H-np.abs(xyz[:,2])
            )
        )

        min_depth = max(
            0.0,float(min_depth)
        )

    else:

        min_depth = np.nan

    return [
        int(triggered),
        count,
        int(temporal),
        int(joint),
        int(temporal or joint),
        score,
        pvalue,
        min_depth
    ]

# ============================================
# 8. Statistical confidence intervals
# ============================================

def exact_interval(k,n,alpha=0.05):

    lo = (
        0.0 if k==0
        else beta.ppf(alpha/2,k,n-k+1)
    )

    hi = (
        1.0 if k==n
        else beta.ppf(
            1-alpha/2,k+1,n-k
        )
    )

    return lo,hi

def upper_bound(k,n,alpha=0.05):

    return (
        1.0 if k==n
        else beta.ppf(
            1-alpha,k+1,n-k
        )
    )

def report(label,mask,decision):

    n = np.count_nonzero(mask)

    k = np.count_nonzero(
        mask & decision
    )

    assert n>0

    lo,hi = exact_interval(k,n)

    print(
        f"{label:32s} | "
        f"{k}/{n} = {100*k/n:.4f}% | "
        f"95% CI=[{100*lo:.4f},"
        f"{100*hi:.4f}]%"
    )

    return k,n,k/n,lo,hi

# Conservative stratified confidence interval.
# Two strata, with Bonferroni-adjusted
# exact binomial intervals.

def stratified_acceptance(
    accepted,multi,weights
):

    total = weights.sum()

    estimate = (
        weights@accepted.astype(float)
    )/total

    lower = 0.0
    upper = 0.0

    for mask in [multi,~multi]:

        n = mask.sum()

        k = np.count_nonzero(
            mask & accepted
        )

        fraction = weights[mask].sum()/total

        lo,hi = exact_interval(
            k,n,alpha=0.025
        )

        lower += fraction*lo
        upper += fraction*hi

    return estimate,lower,upper

# ============================================
# 9. Independent evaluation
# ============================================

def evaluate(population):

    print(
        f"\nSTAGE 10.3c.4 — {population.upper()}"
    )

    output = (
        OUT
        /f"stage10_3c4_{population}_validation.npz"
    )

    assert not output.exists(),(
        "Output already exists",output
    )

    with np.load(
        OUT/f"stage10_3c2_{population}_topology.npz"
    ) as f:

        assert bool(
            f["original_topology_reproduced"]
        )

        assert bool(f["validation_pass"])

        ids = f["full_event_ids"].copy()
        index = f["event_index"].copy()

        positions = f["site_xyz_mm"].copy()
        energies = f["site_energy_keV"].copy()

        selected = f[
            "selected_event_indices"
        ].copy()

        weights = f["selection_weights"].copy()

        exact = f["exact_single"][selected]

        threshold = f[
            "threshold_single"
        ][selected]

        multi = f["true_multi"][selected]

        truth_depth = f[
            "min_significant_boundary_depth_mm"
        ][selected]

    expected = {
        "internal":(8425,2217,710,717),
        "external":(10508,2418,905,918)
    }[population]

    assert len(ids)==expected[0]
    assert len(selected)==expected[1]
    assert exact.sum()==expected[2]
    assert threshold.sum()==expected[3]
    assert multi.sum()==1500

    assert np.isclose(
        weights.sum(),len(ids)
    )

    assert np.all(weights[threshold]==1)

    assert np.all(
        threshold==~multi
    )

    N = len(selected)

    records = np.full(
        (N,len(COLUMNS)),np.nan
    )

    electron_records = np.zeros(
        (N,2),dtype=int
    )

    population_index = int(
        population=="external"
    )

    rng = np.random.default_rng(
        np.random.SeedSequence([
            SEED,population_index
        ])
    )

    calc = nestpy.NESTcalc(
        nestpy.detectors.VDetector()
    )

    order = np.argsort(
        index,kind="stable"
    )

    offsets = np.concatenate([
        [0],
        np.cumsum(
            np.bincount(
                index,minlength=len(ids)
            )
        )
    ])

    local_start = time.monotonic()

    for j,i in enumerate(selected):

        rows = order[
            offsets[i]:offsets[i+1]
        ]

        waveform,extracted,surviving = (
            generate_waveform(
                positions[rows],
                energies[rows],
                rng,
                calc
            )
        )

        records[j] = analyze_event(
            waveform
        )

        electron_records[j] = [
            extracted,surviving
        ]

        if (j+1)%200==0 or j+1==N:

            print(
                f"Processed {j+1}/{N} | "
                f"{time.monotonic()-local_start:.1f} s"
            )

    triggered = records[:,0].astype(bool)
    pulse_count = records[:,1].astype(int)

    temporal = records[:,2].astype(bool)
    joint = records[:,3].astype(bool)
    combined = records[:,4].astype(bool)

    reco_depth = records[:,7]

    usable = triggered & (pulse_count>=1)

    single_like = usable & ~combined

    assert np.array_equal(
        combined,temporal | joint
    )

    assert not np.any(
        temporal & joint
    )

    print("\n===== CLASSIFIER PERFORMANCE =====")

    print("Triggered:",triggered.sum(),"/",N)

    print("Usable:",usable.sum(),"/",N)

    performance = []

    labels = [
        "Temporal multi-site efficiency",
        "Combined multi-site efficiency",
        "Recovered temporal misses",
        "Exact-single false positives",
        "Threshold-single false positives",
        "Exact-single selection loss"
    ]

    for label,mask,decision in zip(
        labels,
        [
            multi,
            multi,
            multi & ~temporal,
            exact,
            threshold,
            exact
        ],
        [
            temporal,
            combined,
            joint,
            combined,
            combined,
            ~single_like
        ]
    ):

        performance.append(
            report(label,mask,decision)
        )

    k = np.count_nonzero(
        exact & combined
    )

    n = exact.sum()

    fpr_upper = upper_bound(k,n)

    simultaneous_upper = upper_bound(
        k,n,alpha=0.025
    )

    certified = fpr_upper<=TARGET_FPR

    simultaneous_certified = (
        simultaneous_upper<=TARGET_FPR
    )

    print(
        "\nOne-sided 95% FPR upper bound:",
        100*fpr_upper,"%"
    )

    print(
        "Two-population adjusted upper bound:",
        100*simultaneous_upper,"%"
    )

    print(
        "Individual FPR target supported:",
        certified
    )

    print(
        "Adjusted FPR target supported:",
        simultaneous_certified
    )

    # ========================================
    # 10. Weighted fiducial rejection
    # ========================================

    print("\n===== WEIGHTED BACKGROUND REJECTION =====")

    full_fraction = len(ids)/20000

    fiducial_results = []

    for margin in MARGINS:

        truth_fid = (
            truth_depth>=margin-1e-8
        )

        reco_fid = (
            usable
            & (reco_depth>=margin-1e-8)
        )

        accepted = single_like & reco_fid

        estimate,lo,hi = stratified_acceptance(
            accepted,multi,weights
        )

        oracle = (
            weights@(
                single_like & truth_fid
            ).astype(float)
        )/weights.sum()

        leak = accepted & ~truth_fid

        weighted_leak = (
            weights@leak.astype(float)
        )

        weighted_accepted = (
            weights@accepted.astype(float)
        )

        weighted_multi = (
            weights@(
                accepted & multi
            ).astype(float)
        )

        contamination = (
            weighted_multi/weighted_accepted
            if weighted_accepted>0
            else np.nan
        )

        per_primary = estimate*full_fraction

        print(
            f"Margin={margin:4.0f} mm | "
            f"Acceptance={100*estimate:7.3f}% | "
            f"Rejection={100*(1-estimate):7.3f}% | "
            f"95% acceptance CI="
            f"[{100*lo:.3f},{100*hi:.3f}]% | "
            f"Per primary={100*per_primary:.3f}%"
        )

        fiducial_results.append([
            margin,
            accepted.sum(),
            weighted_accepted,
            estimate,
            lo,
            hi,
            1-estimate,
            per_primary,
            oracle,
            leak.sum(),
            weighted_leak,
            contamination
        ])

    # ========================================
    # 11. Save validation results
    # ========================================

    np.savez_compressed(
        output,

        population=population,

        full_event_ids=ids[selected],

        selected_event_indices=selected,

        selection_weights=weights,

        full_population_size=len(ids),

        primary_population_size=20000,

        records=records,

        record_columns=COLUMNS,

        electron_records=electron_records,

        electron_columns=[
            "extracted","surviving"
        ],

        exact_single=exact,

        threshold_single=threshold,

        true_multi=multi,

        single_like=single_like,

        truth_boundary_depth_mm=truth_depth,

        performance_labels=labels,

        performance=np.asarray(performance),

        performance_columns=[
            "count",
            "total",
            "rate",
            "ci_lower",
            "ci_upper"
        ],

        fiducial_results=np.asarray(
            fiducial_results
        ),

        fiducial_columns=[
            "margin_mm",
            "accepted_sample_count",
            "estimated_accepted_population_count",
            "conditional_acceptance",
            "conditional_ci_lower",
            "conditional_ci_upper",
            "conditional_rejection",
            "acceptance_per_primary",
            "oracle_fiducial_acceptance",
            "sample_leakage_count",
            "estimated_population_leakage_count",
            "remaining_multi_fraction"
        ],

        fpr_upper_95=fpr_upper,

        fpr_upper_adjusted=simultaneous_upper,

        fpr_certified=certified,

        fpr_adjusted_certified=(
            simultaneous_certified
        ),

        independent_geant4_geometries=True,

        independent_detector_realizations=True,

        original_calibration_preserved=True,

        classifier_retrained=False,

        joint_alpha=JOINT_ALPHA,

        numpy_seed=SEED,

        nest_seed_explicitly_controlled=False,

        analysis_complete=True
    )

    print("\n===== FINAL STATUS =====")

    print("Original calibration preserved: True")

    print("Classifier retrained: False")

    print("Independent geometries: True")

    print("FPR target supported:",certified)

    print("Saved:",output)

    print(
        "Runtime:",
        time.monotonic()-START,
        "seconds"
    )

    print("STAGE 10.3c.4: ANALYSIS COMPLETE")

# ============================================
# 12. Execution
# ============================================

assert len(sys.argv)==2

mode = sys.argv[1]

assert mode in [
    "audit","internal","external"
]

print("STAGE 10.3c.3 — IMPLEMENTATION AUDIT")

audit_classifier()

audit_pulse_finder()

print("STAGE 10.3c.3: PASS")

if mode!="audit":

    evaluate(mode)

