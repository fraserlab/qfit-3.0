"""Checks on the dependency ranges declared for a fresh install.

cvxpy 1.8 dropped NumPy 1.x while qFit still requires it, and the conda-forge
cvxpy builds do not declare that, so every place that declares dependencies
has to cap cvxpy itself.  pyscipopt has to be declared too: without it the
SCIP solver cannot be used.
"""

import os
import re
from importlib import metadata

import pytest
from packaging.requirements import Requirement
from packaging.specifiers import SpecifierSet

REPO_ROOT = os.path.dirname(
    os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
)
DECLARATION_FILES = ["environment.yml", "setup.py", "pyproject.toml", "requirements.txt"]

# First cvxpy release that requires NumPy 2, and later ones that a fresh
# solve has picked (1.8.2 from conda-forge, 1.9.3 in the original report).
CVXPY_NEEDS_NUMPY2 = ["1.8.0", "1.8.2", "1.9.3"]
_REQUIREMENT = re.compile(r"^[A-Za-z0-9][A-Za-z0-9._-]*\s*([<>=!~].*)?$")


def _declared(filename):
    """Returns {package name: SpecifierSet} for one dependency file."""
    with open(os.path.join(REPO_ROOT, filename)) as handle:
        text = handle.read()
    if filename.endswith((".py", ".toml")):
        candidates = re.findall(r"""["']([^"'\n]+)["']""", text)
    else:
        candidates = [
            line.split("#")[0].strip().lstrip("-").strip()
            for line in text.splitlines()
        ]
    declared = {}
    for candidate in candidates:
        if not _REQUIREMENT.match(candidate):
            continue
        # conda writes an exact pin as "scip==9.1" or "scip=9.1".
        candidate = re.sub(r"(?<![<>=!~])=(?!=)", "==", candidate)
        try:
            requirement = Requirement(candidate)
        except Exception:
            continue
        name = requirement.name.lower()
        declared[name] = declared.get(name, SpecifierSet()) & requirement.specifier
    return declared


@pytest.mark.fast
@pytest.mark.parametrize("filename", DECLARATION_FILES)
class TestDependencyPins:
    def test_numpy_is_1x(self, filename):
        numpy_spec = _declared(filename)["numpy"]
        assert numpy_spec.contains("1.26.4")
        assert not numpy_spec.contains("2.0.0")

    def test_cvxpy_excludes_numpy2_only_releases(self, filename):
        cvxpy_spec = _declared(filename)["cvxpy"]
        assert cvxpy_spec.contains("1.6.7")
        for version in CVXPY_NEEDS_NUMPY2:
            assert not cvxpy_spec.contains(version), (
                f"{filename} allows cvxpy {version}, which needs NumPy 2"
            )

    def test_pyscipopt_is_declared(self, filename):
        declared = _declared(filename)
        assert "pyscipopt" in declared, f"{filename} does not install pyscipopt"
        assert declared["pyscipopt"].contains("5.1.1")
        assert not declared["pyscipopt"].contains("5.0.1")

    def test_running_environment_satisfies_declaration(self, filename):
        declared = _declared(filename)
        for name in ("numpy", "cvxpy", "pyscipopt"):
            installed = metadata.version(name)
            assert declared[name].contains(installed), (
                f"installed {name} {installed} is outside {filename}'s range"
            )
