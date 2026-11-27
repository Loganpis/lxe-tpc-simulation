"""Reproduce the archived scientific analysis in an isolated workspace."""

from pathlib import Path
import argparse
import hashlib
import shutil
import subprocess
import sys
import tempfile

import numpy as np

ROOT = Path(__file__).resolve().parents[1]

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument(
    "--stochastic",
    action="store_true",
    help="Also replay both stochastic classifier evaluations."
)
args = parser.parse_args()


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def verify_manifest():
    entries = (ROOT / "SHA256SUMS.txt").read_text().splitlines()

    for line in entries:
        digest, relative = line.split("  ", 1)
        path = ROOT / relative

        assert path.is_file(), relative
        assert sha256(path) == digest, relative

    print("Release integrity:", len(entries), "/", len(entries))


verify_manifest()

work = ROOT / "work"
work.mkdir(exist_ok=True)

replay = Path(tempfile.mkdtemp(
    prefix="reproduction_",
    dir=work
))

shutil.copytree(ROOT / "pipeline", replay / "pipeline")
shutil.copytree(ROOT / "data/reference", replay / "work")

ref = ROOT / "data/reference/Stage10-ExternalSource-build"
out = replay / "work/Stage10-ExternalSource-build"

logs = replay / "logs"
logs.mkdir()


def run(script, *arguments):
    log = logs / (
        Path(script).stem
        + ("_" + "_".join(arguments) if arguments else "")
        + ".log"
    )

    command = [
        sys.executable,
        "-u",
        str(replay / "pipeline" / script),
        *arguments
    ]

    print("Executing:", script, *arguments, flush=True)

    with log.open("w") as stream:
        result = subprocess.run(
            command,
            cwd=replay,
            stdout=stream,
            stderr=subprocess.STDOUT
        )

    if result.returncode:
        print("\n".join(
            log.read_text(errors="replace").splitlines()[-30:]
        ))
        raise RuntimeError(f"Execution failed: {log}")


def clear_output(name):
    path = out / name

    if path.exists():
        assert sha256(path) == sha256(ref / name), name
        path.unlink()


def compare_npz(name):
    with np.load(ref / name) as a, np.load(out / name) as b:

        assert set(a.files) == set(b.files), name

        for key in a.files:
            x, y = a[key], b[key]

            assert x.shape == y.shape, (name, key)

            if x.dtype.kind in "fc":
                equal = np.allclose(
                    x, y,
                    rtol=1e-10,
                    atol=1e-10,
                    equal_nan=True
                )
            else:
                equal = np.array_equal(x, y)

            assert equal, (name, key)

    print("Reproduced:", name)


populations = ["internal", "external"]

for population in populations:
    clear_output(f"stage10_3c2_{population}_topology.npz")

run("stage10_3c2_topology.py")

for population in populations:
    compare_npz(f"stage10_3c2_{population}_topology.npz")

run("stage10_3c34_classifier.py", "audit")

clear_output("stage10_3d_scientific_audit.npz")
run("stage10_3d_scientific_audit.py")
compare_npz("stage10_3d_scientific_audit.npz")

run("stage10_4a_publication_figures.py")
run("stage10_4c_final_documentation.py")

publication = out / "publication"
results = ROOT / "results"

tables = sorted((results / "tables").glob("*.csv"))
assert len(tables) == 5

for table in tables:
    regenerated = publication / "tables" / table.name
    assert sha256(regenerated) == sha256(table), table.name

print("Numerical tables: 5/5 identical")

for suffix in ["png", "svg"]:
    figures = sorted((results / "figures").glob(f"*.{suffix}"))
    assert len(figures) == 7

    for figure in figures:
        regenerated = publication / "figures" / figure.name
        assert regenerated.is_file()
        assert regenerated.stat().st_size > 0

    print(f"Figures regenerated: 7/7 {suffix.upper()}")

assert (
    (publication / "TECHNICAL_REPORT.md").read_text()
    == (results / "TECHNICAL_REPORT.md").read_text()
)

print("Technical report: identical")
print("DETERMINISTIC REPRODUCTION: PASS")

if args.stochastic:

    for population in populations:
        name = f"stage10_3c4_{population}_validation.npz"

        clear_output(name)
        run("stage10_3c34_classifier.py", population)

        with np.load(ref / name) as a, np.load(out / name) as b:

            assert set(a.files) == set(b.files)

            for key in [
                "full_event_ids",
                "selected_event_indices",
                "record_columns"
            ]:
                assert np.array_equal(a[key], b[key]), key

            columns = list(b["record_columns"])

            def column(key):
                return b["records"][:, columns.index(key)]

            multi = column("true_multi").astype(bool)
            single = column("exact_single").astype(bool)
            detected = column("combined_detected").astype(bool)

            print("\nPopulation:", population)
            print(
                "Combined efficiency:",
                100 * detected[multi].mean(), "%"
            )
            print(
                "Exact-single FPR:",
                100 * detected[single].mean(), "%"
            )
            print(
                "Adjusted FPR requirement supported:",
                bool(b["fpr_adjusted_certified"].item())
            )

            assert bool(b["analysis_complete"].item())
            assert not bool(b["classifier_retrained"].item())

    print("STOCHASTIC REPLAY: COMPLETE")
    print("Review stochastic performance before drawing conclusions.")

verify_manifest()

print("\nReproduction workspace:", replay)
print("Archived release files unchanged.")
