import re
import tomllib
from pathlib import Path

REQ_FILE = Path("requirements.txt")
PYP_FILE = Path("pyproject.toml")


def parse_requirements(req_path):
    reqs = []
    with open(req_path, "r") as f:
        for line in f:
            line = line.strip()
            # Skip empties and comments
            if not line or line.startswith("#"):
                continue
            reqs.append(line)
    return reqs


def generate_pyproject(name="distributed-lucj", version="0.1.0"):
    deps = parse_requirements(REQ_FILE)

    pyproject = {
        "build-system": {
            "requires": ["setuptools>=64"],
            "build-backend": "setuptools.build_meta"
        },
        "project": {
            "name": name,
            "version": version,
            "description": "Auto-generated from requirements.txt",
            "readme": "README.md",
            "requires-python": ">=3.13",
            "dependencies": deps,
            "optional-dependencies": {
                "dmrg": ["pyscf-dmrgscf @ git+https://github.com/pyscf/dmrgscf", "block2"],
            },
        }
    }

    # Write out TOML
    import tomli_w
    with open(PYP_FILE, "wb") as f:
        f.write(tomli_w.dumps(pyproject).encode("utf-8"))

    print(f"Generated pyproject.toml with {len(deps)} dependencies.")


if __name__ == "__main__":
    if not REQ_FILE.exists():
        print("No requirements.txt found.")
    else:
        generate_pyproject()

