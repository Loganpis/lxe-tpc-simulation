from pathlib import Path
from collections import Counter
import time

import numpy as np
import uproot

from scipy.optimize import linear_sum_assignment
from scipy.spatial.distance import pdist, cdist

START = time.monotonic()

print("STAGE 10.3c.2 — INDEPENDENT TOPOLOGY")

PROJECTS = (Path(__file__).resolve().parents[1] / "work")

BASE = PROJECTS/"Stage8-VolumeSource-build"
EXT = PROJECTS/"Stage10-ExternalSource-build"
TRANSPORT = EXT/"stage10_3a_transport"

R = 100.0
H = 100.0

FULL_TOL = 1e-6
ENERGY_TOL = 1e-3
SITE_ENERGY_TOL = 1e-6
POSITION_TOL = 1e-6

SIGNIFICANT_ENERGY = 10.0
LOCAL_COMPT_DISTANCE = 1.0

# ============================================
# 1. Boundary depth
# ============================================

def boundary_depth(xyz):

    xyz = np.asarray(xyz)

    radial = R-np.linalg.norm(
        xyz[..., :2],axis=-1
    )

    axial = H-np.abs(xyz[...,2])

    return np.minimum(radial,axial)

# ============================================
# 2. Load full-energy event records
# ============================================

def reconstruct(path,label):

    print(f"\n===== {label.upper()} =====")

    with uproot.open(path) as f:

        events = f["events"].arrays(
            library="np"
        )

        deposits = f["deposits"].arrays(
            library="np"
        )

    ids = events["event_id"].astype(int)

    energy = events["edep_MeV"].astype(float)

    assert len(np.unique(ids))==len(ids)

    full = np.isclose(
        energy,1.0,
        rtol=0,
        atol=FULL_TOL
    )

    order = np.argsort(ids[full])

    full_ids = ids[full][order]

    full_energy = (
        1000*energy[full][order]
    )

    dep_ids = deposits["event_id"].astype(int)

    keep = np.isin(dep_ids,full_ids)

    # Stable sorting preserves the recorded
    # step order within each event.

    selected = np.flatnonzero(keep)

    selected = selected[
        np.argsort(
            dep_ids[selected],
            kind="stable"
        )
    ]

    d = {
        key: deposits[key][selected]
        for key in deposits.keys()
    }

    dep_ids = d["event_id"].astype(int)

    starts = np.searchsorted(
        dep_ids,full_ids,side="left"
    )

    stops = np.searchsorted(
        dep_ids,full_ids,side="right"
    )

    track = d["track_id"].astype(int)
    parent = d["parent_id"].astype(int)
    pdg = d["pdg_code"].astype(int)

    creator = d["creator_process"].astype(str)
    process = d["step_process"].astype(str)

    edep = 1000*d["edep_MeV"]

    pre = np.column_stack([
        d["x_pre_mm"],
        d["y_pre_mm"],
        d["z_pre_mm"]
    ])

    post = np.column_stack([
        d["x_post_mm"],
        d["y_post_mm"],
        d["z_post_mm"]
    ])

    assert np.isfinite(edep).all()
    assert np.all(edep>=0)
    assert np.isfinite(pre).all()
    assert np.isfinite(post).all()

    # ========================================
    # 3. Event-level topology reconstruction
    # ========================================

    site_event_ids = []
    site_types = []
    site_energies = []
    site_positions = []

    residuals = []
    multiplicity = []
    significant_multiplicity = []

    centroids = []
    centroid_depths = []
    dominant_depths = []
    significant_depths = []
    maximum_separations = []

    unresolved_energy = 0.0
    unresolved_processes = Counter()

    photo_fallbacks = 0
    local_compton_count = 0

    for event_row,event_id in enumerate(full_ids):

        a,b = starts[event_row],stops[event_row]

        assert b>a

        rows = np.arange(a,b)

        track_rows = {}

        for j in rows:

            track_rows.setdefault(
                int(track[j]),[]
            ).append(int(j))

        first_row = {
            tid: rr[0]
            for tid,rr in track_rows.items()
        }

        sites = {}

        def add_site(key,kind,position):

            if key not in sites:

                sites[key] = {
                    "type":kind,
                    "xyz":np.asarray(
                        position,dtype=float
                    ).copy(),
                    "energy":0.0
                }

            return key

        # ------------------------------------
        # 3a. Photoelectric gamma interactions
        # ------------------------------------

        for j in rows:

            if pdg[j]==22 and process[j]=="phot":

                key = ("phot",int(track[j]))

                add_site(
                    key,"phot",post[j]
                )

                sites[key]["energy"] += edep[j]

        # ------------------------------------
        # 3b. Primary Compton electron sites
        # ------------------------------------

        for tid,j in first_row.items():

            if pdg[j]==11 and creator[j]=="compt":

                add_site(
                    ("compt",tid),
                    "compt",
                    pre[j]
                )

        # ------------------------------------
        # 3c. Recursive electron ancestry
        # ------------------------------------

        cache = {}

        def resolve_electron(tid,visiting=None):

            nonlocal photo_fallbacks

            if tid in cache:
                return cache[tid]

            if visiting is None:
                visiting = set()

            if tid in visiting:
                raise RuntimeError(
                    "Cyclic track ancestry"
                )

            if tid not in first_row:
                return None

            j = first_row[tid]

            if pdg[j]!=11:
                return None

            visiting.add(tid)

            par = int(parent[j])

            if creator[j]=="compt":

                key = ("compt",tid)

            elif creator[j]=="phot":

                key = ("phot",par)

                if key not in sites:

                    add_site(
                        key,"phot",pre[j]
                    )

                    photo_fallbacks += 1

            elif (
                par in first_row
                and pdg[first_row[par]]==11
            ):

                key = resolve_electron(
                    par,visiting
                )

            else:

                key = None

            visiting.remove(tid)

            cache[tid] = key

            return key

        # Assign each electron track's total
        # deposited energy exactly once.

        for tid,rr in track_rows.items():

            j = rr[0]

            if pdg[j]!=11:
                continue

            deposited = float(
                edep[rr].sum()
            )

            key = resolve_electron(tid)

            if key is None:

                unresolved_energy += deposited

                unresolved_processes[
                    creator[j]
                ] += deposited

            else:

                sites[key]["energy"] += deposited

        # ------------------------------------
        # 3d. Local gamma Compton depositions
        # ------------------------------------

        for j in rows:

            if pdg[j]!=22:
                continue

            if process[j]=="phot":
                continue

            if edep[j]<=0:
                continue

            if process[j]=="compt":

                local_compton_count += 1

                candidates = [
                    key for key in sites
                    if sites[key]["type"]=="compt"
                ]

                key = None

                if candidates:

                    distances = np.array([
                        np.linalg.norm(
                            sites[k]["xyz"]-post[j]
                        )
                        for k in candidates
                    ])

                    nearest = np.argmin(distances)

                    if (
                        distances[nearest]
                        <=LOCAL_COMPT_DISTANCE
                    ):

                        key = candidates[nearest]

                if key is None:

                    key = ("local_compt",int(j))

                    add_site(
                        key,"compt",post[j]
                    )

                sites[key]["energy"] += edep[j]

            else:

                unresolved_energy += edep[j]

                unresolved_processes[
                    process[j]
                ] += edep[j]

        # Detect unexpected depositing particles.

        other = rows[
            (pdg[rows]!=11)
            & (pdg[rows]!=22)
        ]

        for j in other:

            unresolved_energy += edep[j]

            unresolved_processes[
                f"PDG_{pdg[j]}"
            ] += edep[j]

        # ------------------------------------
        # 3e. Event observables
        # ------------------------------------

        active = [
            s for s in sites.values()
            if s["energy"]>0
        ]

        assert active,(
            "No interaction sites",
            event_id
        )

        xyz = np.array([
            s["xyz"] for s in active
        ])

        e = np.array([
            s["energy"] for s in active
        ])

        kinds = np.array([
            s["type"] for s in active
        ])

        residual = (
            full_energy[event_row]-e.sum()
        )

        significant = (
            e>=SIGNIFICANT_ENERGY
        )

        assert significant.any()

        depth = boundary_depth(xyz)

        centroid = np.average(
            xyz,axis=0,weights=e
        )

        dominant = np.argmax(e)

        site_event_ids.extend(
            [event_id]*len(e)
        )

        site_types.extend(kinds)

        site_energies.extend(e)

        site_positions.extend(xyz)

        residuals.append(residual)

        multiplicity.append(len(e))

        significant_multiplicity.append(
            significant.sum()
        )

        centroids.append(centroid)

        centroid_depths.append(
            boundary_depth(centroid)
        )

        dominant_depths.append(
            depth[dominant]
        )

        significant_depths.append(
            depth[significant].min()
        )

        maximum_separations.append(
            pdist(xyz[significant]).max()
            if np.count_nonzero(significant)>1
            else 0.0
        )

    # ========================================
    # 4. Assemble topology dataset
    # ========================================

    site_event_ids = np.asarray(
        site_event_ids,dtype=int
    )

    site_types = np.asarray(site_types)

    site_energies = np.asarray(site_energies)

    site_positions = np.asarray(site_positions)

    residuals = np.asarray(residuals)

    multiplicity = np.asarray(multiplicity)

    significant_multiplicity = np.asarray(
        significant_multiplicity
    )

    event_index = np.searchsorted(
        full_ids,site_event_ids
    )

    valid = np.abs(residuals)<=ENERGY_TOL

    exact_single = multiplicity==1

    threshold_single = (
        significant_multiplicity==1
    )

    true_multi = (
        significant_multiplicity>=2
    )

    print("Full-energy events:",len(full_ids))

    print("Interaction sites:",len(site_energies))

    print("Photoelectric sites:",
          np.sum(site_types=="phot"))

    print("Compton sites:",
          np.sum(site_types=="compt"))

    print("Energy-valid events:",valid.sum())

    print("Total energy residual:",
          residuals.sum(),"keV")

    print("Maximum absolute residual:",
          np.abs(residuals).max(),"keV")

    print("Photoelectric position fallbacks:",
          photo_fallbacks)

    print("Local Compton depositions:",
          local_compton_count)

    print("Unresolved energy:",
          unresolved_energy,"keV")

    print("Unresolved processes:",
          dict(unresolved_processes))

    print("Exact single-site events:",
          exact_single.sum())

    print("Threshold single-site events:",
          threshold_single.sum())

    print("Significant multi-site events:",
          true_multi.sum())

    print("Multi-site fraction:",
          100*true_multi.mean(),"%")

    print("Mean significant multiplicity:",
          significant_multiplicity.mean())

    assert valid.all(),(
        "Energy accounting failure",
        full_ids[~valid][:20]
    )

    assert unresolved_energy<ENERGY_TOL

    assert np.all(
        boundary_depth(site_positions)>=-1e-5
    )

    assert np.array_equal(
        full_ids[event_index],site_event_ids
    )

    assert np.all(
        threshold_single | true_multi
    )

    return dict(

        full_event_ids=full_ids,

        site_event_ids=site_event_ids,

        site_energy_keV=site_energies,

        site_xyz_mm=site_positions,

        site_types=site_types,

        event_index=event_index,

        energy_residual_keV=residuals,

        valid_energy=valid,

        multiplicity=multiplicity,

        multiplicity_10kev=significant_multiplicity,

        exact_single=exact_single,

        threshold_single=threshold_single,

        true_multi=true_multi,

        site_boundary_depth_mm=boundary_depth(
            site_positions
        ),

        centroid_xyz_mm=np.asarray(centroids),

        centroid_boundary_depth_mm=np.asarray(
            centroid_depths
        ),

        dominant_boundary_depth_mm=np.asarray(
            dominant_depths
        ),

        min_significant_boundary_depth_mm=np.asarray(
            significant_depths
        ),

        max_separation_mm=np.asarray(
            maximum_separations
        ),

        validation_pass=True
    )

# ============================================
# 5. Reproduce original topology datasets
# ============================================

def audit_reference(new,reference_path):

    print(
        "\n===== REFERENCE REPRODUCTION ====="
    )

    print("Reference:",reference_path.name)

    with np.load(reference_path) as f:

        old = {
            key:f[key].copy()
            for key in f.files
        }

    assert np.array_equal(
        new["full_event_ids"],
        old["full_event_ids"]
    )

    keys = [
        "multiplicity",
        "multiplicity_10kev",
        "exact_single",
        "threshold_single",
        "true_multi"
    ]

    passed = True

    for key in keys:

        disagreements = np.sum(
            new[key]!=old[key]
        )

        print(
            f"{key:30s} | "
            f"Disagreements={disagreements}"
        )

        passed &= disagreements==0

    # Match sites within each event without
    # assuming identical site-array ordering.

    max_energy_error = 0.0
    max_position_error = 0.0

    type_disagreements = 0
    site_count_disagreements = 0
    site_mismatch_events = []

    n = len(old["full_event_ids"])

    def event_bounds(data):

        index = data["event_index"]

        assert np.all(np.diff(index)>=0)

        start = np.searchsorted(
            index,np.arange(n),side="left"
        )

        stop = np.searchsorted(
            index,np.arange(n),side="right"
        )

        return start,stop

    old_start,old_stop = event_bounds(old)
    new_start,new_stop = event_bounds(new)

    for i in range(n):

        a = slice(old_start[i],old_stop[i])
        b = slice(new_start[i],new_stop[i])

        e1 = old["site_energy_keV"][a]
        e2 = new["site_energy_keV"][b]

        x1 = old["site_xyz_mm"][a]
        x2 = new["site_xyz_mm"][b]

        t1 = old["site_types"][a]
        t2 = new["site_types"][b]

        if len(e1)!=len(e2):

            site_count_disagreements += 1

            site_mismatch_events.append(i)

            continue

        energy_error = np.abs(
            e1[:,None]-e2[None,:]
        )

        position_error = cdist(x1,x2)

        type_error = (
            t1[:,None]!=t2[None,:]
        )

        cost = (
            energy_error
            +position_error
            +1e6*type_error
        )

        row,col = linear_sum_assignment(cost)

        ee = energy_error[row,col].max()
        pe = position_error[row,col].max()

        te = type_error[row,col].sum()

        max_energy_error = max(
            max_energy_error,ee
        )

        max_position_error = max(
            max_position_error,pe
        )

        type_disagreements += te

        if (
            ee>SITE_ENERGY_TOL
            or pe>POSITION_TOL
            or te>0
        ):

            site_mismatch_events.append(i)

    print("Site-count disagreements:",
          site_count_disagreements)

    print("Site-type disagreements:",
          type_disagreements)

    print("Maximum matched energy difference:",
          max_energy_error,"keV")

    print("Maximum matched position difference:",
          max_position_error,"mm")

    print("Events with site mismatches:",
          len(site_mismatch_events))

    passed &= (
        site_count_disagreements==0
        and type_disagreements==0
        and not site_mismatch_events
    )

    for key in [
        "centroid_xyz_mm",
        "centroid_boundary_depth_mm",
        "dominant_boundary_depth_mm",
        "min_significant_boundary_depth_mm",
        "max_separation_mm"
    ]:

        error = np.max(
            np.abs(new[key]-old[key])
        )

        print(
            f"{key:42s} | "
            f"Max difference={error:.3e} mm"
        )

        passed &= error<=POSITION_TOL

    if site_mismatch_events:

        print("\nFirst mismatched events:")

        for i in site_mismatch_events[:5]:

            print(
                "Event ID:",
                old["full_event_ids"][i]
            )

            a = slice(
                old_start[i],old_stop[i]
            )

            b = slice(
                new_start[i],new_stop[i]
            )

            print("Original energies:",
                  old["site_energy_keV"][a])

            print("Reconstructed energies:",
                  new["site_energy_keV"][b])

            print("Original positions:",
                  old["site_xyz_mm"][a])

            print("Reconstructed positions:",
                  new["site_xyz_mm"][b])

    print("Reference reproduction:",passed)

    return bool(passed)

original_paths = {
    "internal":
        BASE/"stage8_21_volume_truth.root",

    "external":
        EXT/"stage10_2b_external_truth.root"
}

reference_pass = []

for population,path in original_paths.items():

    data = reconstruct(
        path,
        f"original {population}"
    )

    passed = audit_reference(
        data,
        EXT/f"stage10_2c_{population}_topology.npz"
    )

    reference_pass.append(passed)

assert all(reference_pass),(
    "Reference reproduction failed. "
    "Independent reconstruction stopped."
)

print("\nBOTH ORIGINAL TOPOLOGIES REPRODUCED")

# ============================================
# 6. Independent topology reconstruction
# ============================================

independent = {}

for population in ["internal","external"]:

    path = (
        TRANSPORT
        /population
        /"transport_validation.root"
    )

    independent[population] = reconstruct(
        path,
        f"independent {population}"
    )

assert len(
    independent["internal"]["full_event_ids"]
)==8425

assert len(
    independent["external"]["full_event_ids"]
)==10508

# ============================================
# 7. Select independent classifier samples
# ============================================

seed = np.random.SeedSequence(10342026)

generators = [
    np.random.default_rng(s)
    for s in seed.spawn(2)
]

N_MULTI = 1500

print("\n===== INDEPENDENT SAMPLE SELECTION =====")

for population,rng in zip(
    ["internal","external"],
    generators
):

    data = independent[population]

    exact = np.flatnonzero(
        data["exact_single"]
    )

    threshold_only = np.flatnonzero(
        data["threshold_single"]
        & ~data["exact_single"]
    )

    multi = np.flatnonzero(
        data["true_multi"]
    )

    assert len(multi)>=N_MULTI

    sampled_multi = np.sort(
        rng.choice(
            multi,
            size=N_MULTI,
            replace=False
        )
    )

    selected = np.sort(
        np.concatenate([
            exact,
            threshold_only,
            sampled_multi
        ])
    )

    assert len(np.unique(selected))==len(selected)

    # Inverse sampling probabilities allow
    # population-level acceptance estimates.

    weights = np.ones(len(selected))

    sampled_mask = data["true_multi"][selected]

    weights[sampled_mask] = (
        len(multi)/N_MULTI
    )

    assert np.isclose(
        weights.sum(),
        len(data["full_event_ids"])
    )

    data.update(

        selected_event_indices=selected,

        selected_event_ids=(
            data["full_event_ids"][selected]
        ),

        selection_weights=weights,

        selected_multi_count=N_MULTI,

        total_multi_count=len(multi),

        selection_seed=10342026,

        original_topology_reproduced=True
    )

    print(f"\n{population.upper()}")

    print("Available multi-site events:",len(multi))

    print("Selected multi-site events:",
          len(sampled_multi))

    print("Selected exact singles:",len(exact))

    print("Selected threshold-only singles:",
          len(threshold_only))

    print("Total classifier sample:",len(selected))

    print("Multi-site sampling weight:",
          len(multi)/N_MULTI)

    print("Weighted population size:",
          weights.sum())

# ============================================
# 8. Save only after successful validation
# ============================================

outputs = {
    population:
        EXT/f"stage10_3c2_{population}_topology.npz"
    for population in independent
}

for output in outputs.values():

    assert not output.exists(),(
        "Output already exists",output
    )

for population,data in independent.items():

    output = outputs[population]

    np.savez_compressed(output,**data)

    print("\nSaved:",output)

print("\n===== FINAL STATUS =====")

print("Original topology reproduction: PASS")

print("Independent energy accounting: PASS")

print("Independent geometry integrity: PASS")

print("Independent sample selection: PASS")

print("Runtime:",time.monotonic()-START,"seconds")

print("STAGE 10.3c.2: VALIDATION COMPLETE")
