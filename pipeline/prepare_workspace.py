from pathlib import Path
import shutil

ROOT = Path(__file__).resolve().parents[1]

REFERENCE = ROOT / "data/reference"
WORK = ROOT / "work"

assert REFERENCE.is_dir()

assert not WORK.exists(), (
    "Working directory already exists. "
    "Existing results will not be overwritten."
)

shutil.copytree(REFERENCE, WORK)

print("Independent working copy created:", WORK)
print("Archived reference datasets unchanged.")
