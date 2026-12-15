"""Tests for qfit.relabel."""

import os
import subprocess
import sys

from .base_test_case import UnitBase

_RELABEL_SCRIPT = """
import sys
from qfit.structure import Structure
from qfit.relabel import Relabeller, RelabellerOptions
structure = Structure.fromfile(sys.argv[1]).reorder()
options = RelabellerOptions(nSims=200, nChains=2)
result = Relabeller(structure, options).run()
print("".join(result.altloc))
"""


class TestRelabeller(UnitBase):

    def test_labels_independent_of_hash_seed(self):
        # Altlocs used to be iterated from a set(), whose order depends on
        # PYTHONHASHSEED, so labels changed from run to run.
        pdb = self._get_file_path("SKH_multiconf.pdb")
        outputs = []
        for seed in ("0", "1", "2"):
            env = dict(os.environ, PYTHONHASHSEED=seed)
            result = subprocess.run(
                [sys.executable, "-c", _RELABEL_SCRIPT, pdb],
                env=env, capture_output=True, text=True, check=True)
            outputs.append(result.stdout.strip().splitlines()[-1])
        assert outputs[0] == outputs[1] == outputs[2]


def _reference_simulated_annealing(self, permutation):
    """Relabeller.SimulatedAnnealing before steps that draw only
    single-conformer residues were skipped."""
    import numpy as np
    from qfit.relabel import cartesian_product
    energyList = []
    numOfClusters = len(max(permutation, key=len))
    energies = np.zeros(numOfClusters)
    clusters = [[] for x in range(numOfClusters)]
    for elems in permutation:
        for j, elem in enumerate(elems):
            clusters[j].append(elem)
    for i, cluster in enumerate(clusters):
        b = cartesian_product(cluster, cluster)
        energies[i] = np.sum(self.metric[b[:, 0], b[:, 1]]) / 2
    energyList.append(np.sum(energies))
    min_occupancy = [np.min(node.q) for node in self.nodes]
    for i in range(self.nSims):
        temperature = 273 * (1 - i / self.nSims)
        tmpPerm = [list(elems) for elems in permutation]
        for x in self.prng.integers(len(tmpPerm), size=5):
            if not tmpPerm[x]:
                continue
            l_index = x - 1
            while l_index >= 0:
                if not tmpPerm[l_index]:
                    break
                if len(tmpPerm[l_index]) != len(tmpPerm[x]):
                    break
                occ1 = min_occupancy[tmpPerm[l_index][0]]
                occ2 = min_occupancy[tmpPerm[x][0]]
                if occ1 != occ2 or occ1 > 0.95:
                    break
                l_index -= 1
            l_index += 1
            u_index = x + 1
            while u_index < len(tmpPerm):
                if not tmpPerm[u_index]:
                    break
                if len(tmpPerm[u_index]) != len(tmpPerm[x]):
                    break
                occ1 = min_occupancy[tmpPerm[u_index][-1]]
                occ2 = min_occupancy[tmpPerm[x][-1]]
                if occ1 != occ2 or occ1 > 0.95:
                    break
                u_index += 1
            u_index -= 1
            ordering = list(range(len(tmpPerm[x])))
            self.prng.shuffle(ordering)
            for counter in range(l_index, u_index + 1):
                tmpPerm[counter] = [tmpPerm[counter][li] for li in ordering]
        tmpCluster = [[] for x in clusters]
        for values in tmpPerm:
            for j, value in enumerate(values):
                tmpCluster[j].append(value)
        tmpEnergies = np.zeros_like(energies)
        for i, cluster in enumerate(tmpCluster):
            b = cartesian_product(cluster, cluster)
            tmpEnergies[i] = np.sum(self.metric[b[:, 0], b[:, 1]]) / 2
        if (
            np.sum(energies) >= np.sum(tmpEnergies)
            or np.exp(-(np.sum(tmpEnergies) - np.sum(energies)) / temperature)
            >= self.prng.uniform()
        ):
            energies = tmpEnergies[:]
            clusters = tmpCluster[:]
            permutation = [list(elems) for elems in tmpPerm]
            energyList.append(np.sum(energies))
    return energyList[-1], permutation


class TestSimulatedAnnealingEquivalence(UnitBase):

    def _compare(self, pdb_name, metric=None, min_skipped=0.0):
        import numpy as np
        from qfit.structure import Structure
        from qfit.relabel import Relabeller, RelabellerOptions
        structure = Structure.fromfile(self._get_file_path(pdb_name)).reorder()
        results = []
        for annealing in (_reference_simulated_annealing,
                          Relabeller.SimulatedAnnealing):
            relabeller = Relabeller(structure, RelabellerOptions(nSims=600,
                                                                 nChains=1))
            if metric is not None:
                relabeller.metric = metric(relabeller.metric)
            chains = []
            for _ in range(3):
                energy, permutation = annealing(relabeller,
                                                relabeller.permutation)
                chains.append((energy, permutation))
            # the generator must have been drawn from identically
            results.append((chains, relabeller.prng.bit_generator.state))
        (ref_chains, ref_state), (new_chains, new_state) = results
        assert new_state == ref_state
        for (ref_e, ref_perm), (new_e, new_perm) in zip(ref_chains, new_chains):
            assert new_perm == ref_perm
            assert np.array_equal(ref_e, new_e, equal_nan=True)
        # how often the shortcut applies in this structure
        single = sum(1 for elems in relabeller.permutation if not elems)
        assert (single / len(relabeller.permutation)) ** 5 >= min_skipped
        return ref_chains

    def test_mostly_single_conformer(self):
        # four of seven residues have a single conformer: some steps are skipped
        chains = self._compare("GNNAFNS_multiconf.pdb", min_skipped=0.05)
        assert any(perm for _, perm in chains)

    def test_all_multiconformer(self):
        self._compare("SKH_multiconf.pdb")

    def test_nan_energy(self):
        # with a NaN energy no step is accepted, and every step draws a
        # uniform number; the shortcut must not skip that draw
        import numpy as np

        def with_nan(metric):
            metric = np.array(metric, dtype=float)
            metric[:] = np.nan
            return metric

        self._compare("GNNAFNS_multiconf.pdb", metric=with_nan)
