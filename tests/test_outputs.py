"""Output artefacts: the VMD colouring script, the optional PNG plots, the summaries."""
import contextlib
import io
import json
import os
import sys
import unittest

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)                                   # reuse the synthetic builders
sys.path.insert(0, os.path.join(HERE, "..", "scripts"))

import aggregate  # noqa: E402
import analyze  # noqa: E402
import study_report  # noqa: E402
from test_core import ToolCase, write_dcd, write_psf  # noqa: E402

try:
    import matplotlib  # noqa: F401
    HAVE_MPL = True
except ImportError:
    HAVE_MPL = False


def _three_molecule_case(d, add_water=False):
    """Two molecules touching at 5 A centre distance, one far away.

    Returns the case directory; run aggregate.main on it and the first two
    molecules must come out as one cluster, the third as a singleton.
    """
    centers = [(50.0, 50.0, 50.0), (55.0, 50.0, 50.0), (20.0, 20.0, 20.0)]
    atoms = []
    for resid, center in enumerate(centers, 1):
        for k in range(8):
            atoms.append((resid, "DYE", f"C{k + 1}", "C", 0.0, 12.010))
    if add_water:
        atoms.append((4, "TIP3", "OH2", "O", 0.0, 16.0))
    offs = np.array([(sx * 1.25, sy * 1.25, sz * 1.25)
                     for sx in (-1, 1) for sy in (-1, 1) for sz in (-1, 1)])
    frames = [np.vstack([np.asarray(c) + offs for c in centers]) for _ in range(2)]
    if add_water:
        frames = [np.vstack([f, [[10.0, 10.0, 10.0]]]) for f in frames]
    write_psf(os.path.join(d, "ionized.psf"), atoms)
    write_dcd(os.path.join(d, "t.dcd"), frames)
    return d


class TestVmdScript(ToolCase):
    def test_clusters_and_singletons(self):
        d = _three_molecule_case(self.dir)
        rc = aggregate.main(["--dir", d, "--traj", "t.dcd", "--vmd-out"])
        self.assertEqual(rc, 0)
        path = os.path.join(d, "analysis", "clusters_vmd.tcl")
        with open(path, encoding="utf-8") as fh:
            tcl = fh.read()
        self.assertIn("mol delrep 0", tcl)
        # the touching pair share one coloured selection
        self.assertIn("resname DYE and resid 1 2", tcl)
        # the far molecule ends up in the grey singleton selection
        self.assertIn("resid 3", tcl)
        # no water in the PSF -> no solvent representation, 2 addreps total
        self.assertNotIn("water", tcl)
        self.assertEqual(tcl.count("mol addrep"), 2)

    def test_solvent_gets_its_own_dim_rep(self):
        d = _three_molecule_case(self.dir, add_water=True)
        rc = aggregate.main(["--dir", d, "--traj", "t.dcd", "--vmd-out"])
        self.assertEqual(rc, 0)
        path = os.path.join(d, "analysis", "clusters_vmd.tcl")
        with open(path, encoding="utf-8") as fh:
            tcl = fh.read()
        self.assertIn("water or ion", tcl)
        # solvent rep + one cluster rep + one singleton rep
        self.assertEqual(tcl.count("mol addrep"), 3)


class TestSummaryDiscovery(ToolCase):
    """study_report must find the summaries aggregate.py writes by default."""

    def _write(self, path):
        os.makedirs(os.path.dirname(path), exist_ok=True)
        with open(path, "w", encoding="utf-8") as fh:
            fh.write("summary\n")
        return path

    def test_natural_layout_is_the_default(self):
        # what aggregate.py --dir <root>/sys writes
        nat = self._write(os.path.join(self.dir, "sys", "analysis", "summary.txt"))
        flat_root = os.path.join(self.dir, "_analysis", "compare")
        self.assertEqual(study_report.find_summary(self.dir, flat_root, "sys", False), nat)

    def test_flat_layout_is_the_fallback(self):
        flat_root = os.path.join(self.dir, "_analysis", "compare")
        flat = self._write(os.path.join(flat_root, "sys", "summary.txt"))
        self.assertEqual(study_report.find_summary(self.dir, flat_root, "sys", False), flat)

    def test_explicit_analysis_root_wins_over_natural(self):
        nat = self._write(os.path.join(self.dir, "sys", "analysis", "summary.txt"))
        flat_root = os.path.join(self.dir, "_analysis", "compare")
        flat = self._write(os.path.join(flat_root, "sys", "summary.txt"))
        self.assertEqual(study_report.find_summary(self.dir, flat_root, "sys", True), flat)
        self.assertEqual(study_report.find_summary(self.dir, flat_root, "sys", False), nat)

    def test_missing_everywhere_returns_none(self):
        flat_root = os.path.join(self.dir, "_analysis", "compare")
        self.assertIsNone(study_report.find_summary(self.dir, flat_root, "sys", False))


@unittest.skipUnless(HAVE_MPL, "matplotlib not installed")
class TestPlots(ToolCase):
    def test_all_pngs_are_rendered(self):
        size_counts = {1: 4, 2: 2, 5: 1}
        series = [(0.0, 3, 5, 1.6), (0.2, 3, 5, 1.7), (0.4, 2, 4, 1.8)]
        shape_rows = [(0.0, 5, 6.1, 0.1, 0.1, 0.05, "sphere"),
                      (0.2, 5, 6.2, 0.1, 0.1, 0.05, "sphere"),
                      (0.4, 4, 5.9, 0.1, 0.1, 0.05, "sphere")]
        shell = np.arange(0.0, 10.0, 1.0)
        dens = np.ones(len(shell) - 1)
        n = aggregate.write_plots(self.dir, size_counts, 7, series, shape_rows,
                                  (shell, dens), "time (ns)")
        self.assertEqual(n, 4)
        for name in ("clusters_distribution.png", "clusters_timeseries.png",
                     "shape_rg.png", "density_profile.png"):
            p = os.path.join(self.dir, name)
            self.assertTrue(os.path.exists(p) and os.path.getsize(p) > 1000, name)

    def test_without_density_profile(self):
        n = aggregate.write_plots(self.dir, {1: 1, 3: 1}, 2,
                                  [(0.0, 1, 3, 2.0), (1.0, 1, 3, 2.0)],
                                  [(0.0, 3, 5.0, 0.1, 0.1, 0.05, "sphere"),
                                   (1.0, 3, 5.1, 0.1, 0.1, 0.05, "sphere")],
                                  None, "frame")
        self.assertEqual(n, 3)


if __name__ == "__main__":
    unittest.main(verbosity=2)


class TestMixedCadence(ToolCase):
    """A window mixing a 2 ps and a 20 ps segment must not be averaged frame by frame."""

    def _summary(self, *extra):
        centers = [(50.0, 50.0, 50.0), (55.0, 50.0, 50.0), (20.0, 20.0, 20.0)]
        atoms = [(resid, "DYE", f"C{k + 1}", "C", 0.0, 12.010)
                 for resid in range(1, 4) for k in range(8)]
        write_psf(self.p("ionized.psf"), atoms)
        offs = np.array([(sx * 1.25, sy * 1.25, sz * 1.25)
                         for sx in (-1, 1) for sy in (-1, 1) for sz in (-1, 1)])
        xyz = np.vstack([np.asarray(c) + offs for c in centers])
        write_dcd(self.p("a.dcd"), [xyz] * 20, istart=0, nsavc=1000)        # 2 ps apart
        write_dcd(self.p("b.dcd"), [xyz] * 10, istart=20000, nsavc=10000)   # 20 ps apart
        rc = aggregate.main(["--dir", self.dir, "--traj", "a.dcd", "b.dcd", *extra])
        self.assertEqual(rc, 0)
        with open(os.path.join(self.dir, "analysis", "summary.txt"), encoding="utf-8") as fh:
            return fh.read()

    def test_thinned_to_the_coarsest_cadence_by_default(self):
        txt = self._summary()
        self.assertIn("mixed frame spacing (2/20 ps) thinned to the coarsest cadence "
                      "(20 ps), 30 -> 12 frames", txt)
        self.assertIn("frames     : 12 (stride 1)", txt)

    def test_keep_mixed_analyses_every_frame_and_records_the_bias(self):
        txt = self._summary("--keep-mixed")
        self.assertIn("frames     : 30 (stride 1)", txt)
        self.assertIn("kept as requested", txt)
        # 20 frames x 2 ps is 0.038 ns, 10 frames x 20 ps is 0.18 ns
        self.assertIn("a.dcd covers 18% of the time with 67% of the frames", txt)
        self.assertIn("b.dcd covers 82% of the time with 33% of the frames", txt)


class TestSummariesKeptApart(ToolCase):
    """Both analysis tools write summary.txt into <dir>/analysis; neither run may take
    the other's summary away."""

    def _case(self):
        centers = [(50.0, 50.0, 50.0), (55.0, 50.0, 50.0), (20.0, 20.0, 20.0)]
        atoms = [(resid, "DYE", f"C{k + 1}", "C", 0.0, 12.010)
                 for resid in range(1, 4) for k in range(8)]
        write_psf(self.p("ionized.psf"), atoms)
        offs = np.array([(sx * 1.25, sy * 1.25, sz * 1.25)
                         for sx in (-1, 1) for sy in (-1, 1) for sz in (-1, 1)])
        xyz = np.vstack([np.asarray(c) + offs for c in centers])
        write_dcd(self.p("t.dcd"), [xyz] * 3)
        # C1..C4 share one face of the cube, so they are a flat ring for analyze.py
        case = {"name": "sys", "psf": "ionized.psf", "pdb": "ionized.pdb", "ligand_resname": "DYE",
                "timestep_fs": 2.0,
                "analysis": {"plane_groups": {"ring1": ["C1", "C2", "C3", "C4"]},
                             "plane_pair": ["ring1", "ring1"], "rdf_pairs": [],
                             "cluster_cutoff_A": 4.0}}
        with open(self.p("case.json"), "w", encoding="utf-8") as fh:
            json.dump(case, fh)

    def _read(self, name):
        with open(os.path.join(self.dir, "analysis", name), encoding="utf-8") as fh:
            return fh.read()

    def test_the_second_tool_leaves_the_first_summary_intact(self):
        self._case()
        self.assertEqual(aggregate.main(["--dir", self.dir, "--traj", "t.dcd"]), 0)
        first = self._read("summary.txt")
        self.assertIn("radius of gyration", first)
        self.assertEqual(analyze.main(["--dir", self.dir, "--traj", "t.dcd"]), 0)
        self.assertEqual(self._read("aggregate_summary.txt"), first)
        self.assertEqual(self._read("analyze_summary.txt"), self._read("summary.txt"))
        self.assertIn("slip angle", self._read("summary.txt"))
        self.assertNotIn("radius of gyration", self._read("summary.txt"))


class TestPercolationInStudyReport(ToolCase):
    """study_report reads the percolating frames out of shape.csv, or out of the summary."""

    SUMMARY = ("slip angle: mean 20.0 deg, J-type (> 32 deg) 90.0%\n"
               "stacked pairs (lateral <= 6.0 A, |d| <= 8.0 A): interplanar d median 3.5 A, "
               "mean 3.6 A, 90.0% within 4 A\n"
               "nearest neighbour: median 5.2 A, mean 5.3 A\n"
               "clusters (cutoff 4.0 A, contact): 100.0% of frames have clusters, "
               "largest ever 20 molecules\n"
               "assembly trend: mean cluster 5.0 -> 6.0 molecules (stable)\n")

    def _report(self, shapes, extra=""):
        d = os.path.join(self.dir, "sys")
        os.makedirs(os.path.join(d, "analysis"))
        write_psf(os.path.join(d, "ionized.psf"), [(1, "LIG", "C1", "C", 0.0, 12.010)])
        with open(os.path.join(d, "analysis", "summary.txt"), "w", encoding="utf-8") as fh:
            fh.write(self.SUMMARY + extra)
        if shapes is not None:
            with open(os.path.join(d, "analysis", "shape.csv"), "w", encoding="utf-8") as fh:
                fh.write("time_ns,largest_cluster,Rg_A,asphericity,acylindricity,"
                         "rel_anisotropy,shape\n")
                for k, s in enumerate(shapes):
                    fh.write(f"{float(k)},5,6.0,0.1,0.1,0.05,{s}\n")
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf):
            rc = study_report.main(["--root", self.dir])
        return rc, buf.getvalue()

    def test_a_few_percolating_frames_are_reported_and_do_not_block(self):
        rc, out = self._report(["rod"] * 8 + ["percolating"] * 2)
        self.assertEqual(rc, 0)
        self.assertIn("wraps around the periodic box in 2 of 10 frames (20.0%)", out)
        self.assertNotIn("Largest cluster is a discrete object", out)

    def test_a_cluster_that_percolates_most_of_the_time_blocks_the_size_claim(self):
        rc, out = self._report(["percolating"] * 6 + ["rod"] * 4)
        self.assertEqual(rc, 2)
        self.assertIn("[BLOCKED] Largest cluster is a discrete object", out)
        self.assertIn("wraps around the periodic box in 6 of 10 frames (60.0%)", out)

    def test_without_shape_csv_nothing_is_claimed_about_percolation(self):
        rc, out = self._report(None)
        self.assertEqual(rc, 0)
        self.assertNotIn("percolation", out)

    def test_the_summary_line_is_read_when_analyze_py_ran_alone(self):
        # analyze.py writes no shape.csv; its own PERCOLATION line carries the count
        rc, out = self._report(None, extra=(
            "PERCOLATION: the largest cluster wraps around the periodic box in 6 of 10 frames "
            "-- there it is a contact network joined to its own image, not a discrete "
            "aggregate, and its size is not an aggregate size.\n"))
        self.assertEqual(rc, 2)
        self.assertIn("[BLOCKED] Largest cluster is a discrete object", out)
        self.assertIn("wraps around the periodic box in 6 of 10 frames (60.0%)", out)
