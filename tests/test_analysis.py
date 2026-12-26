"""Analysis maths: shape descriptors, periodic-boundary handling, clustering."""
import json
import os
import sys
import unittest

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "scripts"))
sys.path.insert(0, HERE)
import aggregate  # noqa: E402
import analyze  # noqa: E402
from test_core import ToolCase, write_dcd, write_psf  # noqa: E402


class TestGyration(unittest.TestCase):
    def test_single_atom_is_degenerate(self):
        rg, asp, acyl, kappa, shape = aggregate.gyration(np.zeros((1, 3)))
        self.assertEqual(shape, "single")
        self.assertEqual(rg, 0.0)

    def test_uniform_sphere_is_isotropic(self):
        rng = np.random.default_rng(0)
        # points on a sphere surface are isotropic by symmetry
        v = rng.normal(size=(2000, 3))
        v /= np.linalg.norm(v, axis=1)[:, None]
        rg, asp, acyl, kappa, shape = aggregate.gyration(v * 10.0)
        self.assertLess(kappa, 0.05)
        self.assertEqual(shape, "sphere")

    def test_linear_chain_is_a_rod(self):
        t = np.linspace(-20, 20, 200)
        pts = np.column_stack([t, np.zeros_like(t), np.zeros_like(t)])
        rg, asp, acyl, kappa, shape = aggregate.gyration(pts)
        self.assertGreater(kappa, 0.5)
        self.assertEqual(shape, "rod")
        # compare against the definition rather than the continuum limit
        c = pts.mean(axis=0)
        self.assertAlmostEqual(rg, float(np.sqrt(((pts - c) ** 2).sum(axis=1).mean())), places=6)

    def test_flat_slab_is_discriminated(self):
        rng = np.random.default_rng(1)
        xy = rng.uniform(-10, 10, size=(3000, 2))
        pts = np.column_stack([xy, np.zeros(len(xy))])
        rg, asp, acyl, kappa, shape = aggregate.gyration(pts)
        self.assertIn(shape, ("slab", "irregular"))
        self.assertGreater(kappa, 0.1)

    def test_rg_matches_definition(self):
        pts = np.array([[0.0, 0, 0], [2.0, 0, 0], [0, 2.0, 0], [0, 0, 2.0]])
        c = pts.mean(axis=0)
        expected = float(np.sqrt(((pts - c) ** 2).sum(axis=1).mean()))
        rg, *_ = aggregate.gyration(pts)
        self.assertAlmostEqual(rg, expected, places=6)


class TestPeriodic(unittest.TestCase):
    """Regression: a cluster straddling the boundary must not get a huge Rg."""

    def test_gather_cluster_rejoins_across_boundary(self):
        cell = np.diag([100.0, 100.0, 100.0])
        # two molecules, one at x=2 and one at x=98: 4 A apart through the boundary
        m0 = np.array([[2.0, 50.0, 50.0], [3.0, 50.0, 50.0]])
        m1 = np.array([[98.0, 50.0, 50.0], [99.0, 50.0, 50.0]])
        pts, percolating = aggregate.gather_cluster([m0, m1], [0, 1], cell)
        span = pts.max(axis=0) - pts.min(axis=0)
        self.assertLess(float(span[0]), 10.0, "molecules were not brought together")
        rg, *_ = aggregate.gyration(pts)
        self.assertLess(rg, 10.0)
        self.assertFalse(percolating)

    def test_gather_cluster_keeps_separate_clusters_apart(self):
        cell = np.diag([100.0, 100.0, 100.0])
        m0 = np.array([[10.0, 10.0, 10.0]])
        m1 = np.array([[60.0, 60.0, 60.0]])
        pts, _ = aggregate.gather_cluster([m0, m1], [0, 1], cell)
        self.assertGreater(float(np.linalg.norm(pts[1] - pts[0])), 30.0)

    def test_gather_cluster_keeps_a_cluster_larger_than_half_the_box_whole(self):
        """Found by cross-validating against an independent implementation.

        Placing every molecule relative to the first member folds the far end of
        a cluster that reaches beyond half the box onto the wrong image; on a real
        trajectory that shifted a large part of a big cluster by a full box length
        and made its radius of gyration and shape wrong.
        """
        cell = np.diag([100.0, 100.0, 100.0])
        # a straight column of 21 molecules 4 A apart, 10 -> 90 A: the far end is
        # 80 A from the first molecule, well beyond the half box of 50 A
        mols = [np.array([[10.0 + 4.0 * k, 50.0, 50.0]]) for k in range(21)]
        links = [(k, k + 1) for k in range(20)]
        pts, percolating = aggregate.gather_cluster(mols, list(range(21)), cell, links)
        xs = pts[:, 0]
        self.assertFalse(percolating, "an open column is not joined to its own image")
        self.assertTrue(np.allclose(np.diff(xs), 4.0), "column is not straight after unwrapping")
        self.assertAlmostEqual(float(xs.max() - xs.min()), 80.0, places=6)
        rg, *_ = aggregate.gyration(pts)
        # 21 equally spaced points a distance h apart: variance h^2 (n^2 - 1) / 12
        self.assertAlmostEqual(rg, 4.0 * np.sqrt((21.0 ** 2 - 1.0) / 12.0), places=6)

    def test_gather_cluster_flags_a_cluster_joined_to_its_own_image(self):
        cell = np.diag([100.0, 100.0, 100.0])
        # 25 molecules 4 A apart all around the box: the last is 4 A from the image of the first
        mols = [np.array([[4.0 * k, 50.0, 50.0]]) for k in range(25)]
        links = [(k, k + 1) for k in range(24)] + [(24, 0)]
        _pts, percolating = aggregate.gather_cluster(mols, list(range(25)), cell, links)
        self.assertTrue(percolating, "a contact graph with a cycle around the box percolates")


class TestContactSearch(unittest.TestCase):
    def test_contact_search_finds_tip_to_tip_contacts_of_long_molecules(self):
        """The centroid pre-filter must be an exact bound, not a fixed margin.

        Two long molecules touching end to end have their centroids further apart
        than cutoff + 12 A; a fixed 12 A margin lost such pairs on real
        trajectories, and with them the contacts that join clusters.
        """
        cell = np.diag([100.0, 100.0, 100.0])
        # two 18 A long molecules end to end: nearest atoms 3.5 A apart, centroids 21.5 A
        a = np.array([[1.0, 50.0, 50.0], [19.0, 50.0, 50.0]])
        b = np.array([[22.5, 50.0, 50.0], [40.5, 50.0, 50.0]])
        labels = aggregate.cluster_labels([a, b], cell, cutoff=4.0, mode="contact")
        self.assertEqual(labels[0], labels[1])
        # the same criterion in analyze.py
        self.assertEqual(analyze.cluster_sizes([a, b], cell, 4.0, "contact"), [2])
        # a third molecule whose nearest atom is 4.5 A away stays separate
        c = np.array([[45.0, 50.0, 50.0], [63.0, 50.0, 50.0]])
        labels = aggregate.cluster_labels([a, b, c], cell, cutoff=4.0, mode="contact")
        self.assertEqual(labels[0], labels[1])
        self.assertNotEqual(labels[1], labels[2])

    def test_contact_search_matches_a_brute_force_search(self):
        rng = np.random.default_rng(7)
        cell = np.diag([60.0, 60.0, 60.0])
        # 40 elongated two-atom molecules scattered at random: every pair checked directly
        centres = rng.uniform(0.0, 60.0, (40, 3))
        axes = rng.normal(size=(40, 3))
        axes /= np.linalg.norm(axes, axis=1)[:, None]
        mols = [np.array([c - 9.0 * ax, c + 9.0 * ax]) for c, ax in zip(centres, axes)]
        labels = aggregate.cluster_labels(mols, cell, cutoff=4.0, mode="contact")
        touched = np.zeros((40, 40), dtype=bool)
        for i in range(40):
            for j in range(i + 1, 40):
                d = mols[i][:, None, :] - mols[j][None, :, :]
                d -= np.round(d / 60.0) * 60.0
                touched[i, j] = np.sqrt((d ** 2).sum(axis=2)).min() <= 4.0
        # transitive closure by repeated sweeps, with no pre-filter of any kind
        reach = (touched | touched.T).astype(np.uint8)
        for _ in range(40):
            reach = ((reach @ reach) > 0).astype(np.uint8) | reach
        reach = reach.astype(bool)
        for i in range(40):
            for j in range(i + 1, 40):
                self.assertEqual(labels[i] == labels[j], bool(reach[i, j]), (i, j))


class TestPercolationReported(ToolCase):
    def test_a_cluster_joined_to_its_own_image_is_reported_as_such(self):
        # 25 one-atom molecules 4 A apart all around a 100 A box
        atoms = [(k + 1, "DYE", "C1", "C", 0.0, 12.010) for k in range(25)]
        write_psf(self.p("ionized.psf"), atoms)
        frame = np.array([[4.0 * k, 50.0, 50.0] for k in range(25)], dtype=np.float32)
        write_dcd(self.p("t.dcd"), [frame, frame])
        rc = aggregate.main(["--dir", self.dir, "--traj", "t.dcd"])
        self.assertEqual(rc, 0)
        with open(os.path.join(self.dir, "analysis", "summary.txt"), encoding="utf-8") as fh:
            summary = fh.read()
        self.assertIn("PERCOLATION: the largest cluster wraps around the periodic box in "
                      "2 of 2 frames", summary)
        self.assertIn("not defined, the cluster percolates in every frame", summary)
        self.assertNotIn("radial density peaks", summary)
        self.assertIn("shape of the largest cluster: percolating 2", summary)
        with open(os.path.join(self.dir, "analysis", "shape.csv"), encoding="utf-8") as fh:
            rows = fh.read().splitlines()[1:]
        self.assertEqual(len(rows), 2)
        self.assertTrue(all(r.endswith(",percolating") and ",nan," in r for r in rows))

    def test_the_last_rg_says_when_it_is_not_the_last_frame(self):
        # frame 1: an open column of 24 plus one free molecule; frame 2: the ring
        atoms = [(k + 1, "DYE", "C1", "C", 0.0, 12.010) for k in range(25)]
        write_psf(self.p("ionized.psf"), atoms)
        column = np.array([[2.0 + 4.0 * k, 50.0, 50.0] for k in range(24)]
                          + [[50.0, 90.0, 90.0]], dtype=np.float32)
        ring = np.array([[4.0 * k, 50.0, 50.0] for k in range(25)], dtype=np.float32)
        rg = 4.0 * np.sqrt((24.0 ** 2 - 1.0) / 12.0)      # 24 points 4 A apart
        write_dcd(self.p("t.dcd"), [column, ring])
        self.assertEqual(aggregate.main(["--dir", self.dir, "--traj", "t.dcd"]), 0)
        with open(os.path.join(self.dir, "analysis", "aggregate_summary.txt"), encoding="utf-8") as fh:
            line = [ln for ln in fh if ln.startswith("radius of gyration")][0]
        self.assertIn(f"last discrete frame {rg:.2f} A", line)
        self.assertIn("(1 of 2 frames, see PERCOLATION)", line)
        # with the discrete frame last, the label stays the plain one
        write_dcd(self.p("t.dcd"), [ring, column])
        self.assertEqual(aggregate.main(["--dir", self.dir, "--traj", "t.dcd"]), 0)
        with open(os.path.join(self.dir, "analysis", "aggregate_summary.txt"), encoding="utf-8") as fh:
            line = [ln for ln in fh if ln.startswith("radius of gyration")][0]
        self.assertIn(f", last {rg:.2f} A", line)
        self.assertNotIn("last discrete frame", line)


class TestPercolationInAnalyze(ToolCase):
    """analyze.py alone must not sell a network as a big aggregate."""

    def _case(self, xyz):
        atoms = [(k + 1, "DYE", "C1", "C", 0.0, 12.010) for k in range(len(xyz))]
        write_psf(self.p("ionized.psf"), atoms)
        frame = np.array(xyz, dtype=np.float32)
        write_dcd(self.p("t.dcd"), [frame, frame])
        with open(self.p("case.json"), "w", encoding="utf-8") as fh:
            json.dump({"name": "sys", "psf": "ionized.psf", "ligand_resname": "DYE"}, fh)
        self.assertEqual(analyze.main(["--dir", self.dir, "--traj", "t.dcd"]), 0)
        with open(os.path.join(self.dir, "analysis", "analyze_summary.txt"), encoding="utf-8") as fh:
            return fh.read()

    def test_a_cluster_joined_to_its_own_image_is_reported(self):
        summary = self._case([[4.0 * k, 50.0, 50.0] for k in range(25)])
        self.assertIn("PERCOLATION: the largest cluster wraps around the periodic box in "
                      "2 of 2 frames", summary)

    def test_an_ordinary_system_gets_no_percolation_line(self):
        summary = self._case([[40.0, 50.0, 50.0], [44.0, 50.0, 50.0], [80.0, 80.0, 80.0]])
        self.assertNotIn("PERCOLATION", summary)
        self.assertIn("clusters (cutoff 4.0 A, contact):", summary)


class TestBoxWarningReported(ToolCase):
    """A sheared box makes every periodic distance approximate; the tools must say so."""

    XYZ = [[40.0, 50.0, 50.0], [44.0, 50.0, 50.0], [80.0, 80.0, 80.0]]

    def _run(self, tool, cell):
        atoms = [(k + 1, "DYE", "C1", "C", 0.0, 12.010) for k in range(3)]
        write_psf(self.p("ionized.psf"), atoms)
        frame = np.array(self.XYZ, dtype=np.float32)
        write_dcd(self.p("t.dcd"), [frame, frame], cell=cell)
        if tool is analyze:
            with open(self.p("case.json"), "w", encoding="utf-8") as fh:
                json.dump({"name": "sys", "psf": "ionized.psf", "ligand_resname": "DYE"}, fh)
        self.assertEqual(tool.main(["--dir", self.dir, "--traj", "t.dcd"]), 0)
        name = "aggregate_summary.txt" if tool is aggregate else "analyze_summary.txt"
        with open(os.path.join(self.dir, "analysis", name), encoding="utf-8") as fh:
            return fh.read()

    def test_a_rectangular_box_raises_no_warning(self):
        for tool in (aggregate, analyze):
            self.assertNotIn("BOX WARNING", self._run(tool, (100.0, 0.0, 100.0, 0.0, 0.0, 100.0)))

    def test_a_sheared_box_is_reported_with_its_tilt(self):
        t = np.radians(10.0)
        for tool in (aggregate, analyze):
            txt = self._run(tool, (100.0, 80.0 * np.sin(t), 80.0 * np.cos(t), 0.0, 0.0, 100.0))
            self.assertIn("BOX WARNING: the box is not rectangular -- its angles leave 90 deg "
                          "by up to 10.0 deg in 2 of 2 frames", txt)

    def test_a_box_that_barely_moves_is_not_reported(self):
        t = np.radians(0.2)
        self.assertNotIn("BOX WARNING", self._run(
            aggregate, (100.0, 100.0 * np.sin(t), 100.0 * np.cos(t), 0.0, 0.0, 100.0)))


class TestClustering(unittest.TestCase):
    def test_two_groups_are_separated(self):
        cell = np.diag([100.0, 100.0, 100.0])
        # molecules 0,1 close together; 2,3 close together; groups far apart
        mols = [
            np.array([[10.0, 10.0, 10.0]]),
            np.array([[13.0, 10.0, 10.0]]),
            np.array([[60.0, 60.0, 60.0]]),
            np.array([[63.0, 60.0, 60.0]]),
        ]
        labels = aggregate.cluster_labels(mols, cell, cutoff=4.0, mode="contact")
        self.assertEqual(labels[0], labels[1])
        self.assertEqual(labels[2], labels[3])
        self.assertNotEqual(labels[0], labels[2])

    def test_centroid_mode_respects_cutoff(self):
        cell = np.diag([100.0, 100.0, 100.0])
        mols = [np.array([[10.0, 10.0, 10.0]]), np.array([[16.0, 10.0, 10.0]])]
        near = aggregate.cluster_labels(mols, cell, cutoff=8.0, mode="centroid")
        far = aggregate.cluster_labels(mols, cell, cutoff=3.0, mode="centroid")
        self.assertEqual(near[0], near[1])
        self.assertNotEqual(far[0], far[1])

    def test_groups_sorted_by_size(self):
        cell = np.diag([200.0, 200.0, 200.0])
        mols = [np.array([[10.0, 10, 10]]), np.array([[12.0, 10, 10]]),
                np.array([[150.0, 150, 150]])]
        labels = aggregate.cluster_labels(mols, cell, cutoff=4.0, mode="contact")
        groups = aggregate.group_by_label(labels)
        self.assertEqual(len(groups), 2)
        self.assertEqual(len(groups[0]), 2)


class TestAnalyzeHelpers(unittest.TestCase):
    def test_safe_name_strips_path_separators(self):
        self.assertEqual(analyze.safe_name("ring:ring1"), "ring-ring1")
        self.assertEqual(analyze.safe_name("C5|O3"), "C5-O3")

    def test_plane_normal_of_a_known_plane(self):
        # points in the z = 5 plane -> normal along z
        pts = np.array([[0.0, 0, 5], [1.0, 0, 5], [0, 1.0, 5], [1.0, 1.0, 5]])
        c, n, rms = analyze.namdlib.plane(pts) if hasattr(analyze, "namdlib") else (None, None, None)
        if n is None:
            import namdlib
            c, n, rms = namdlib.plane(pts)
        self.assertAlmostEqual(abs(float(n[2])), 1.0, places=6)
        self.assertLess(rms, 1e-6)


if __name__ == "__main__":
    unittest.main(verbosity=2)