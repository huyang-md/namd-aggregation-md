"""Readers: PSF, PDB, XSC, DCD. Builds synthetic files so no MD data is needed."""
import os
import struct
import sys
import tempfile
import unittest

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "scripts"))
import namdlib  # noqa: E402


# --------------------------------------------------------------------------- #
# synthetic file builders
# --------------------------------------------------------------------------- #
def write_dcd(path, coords_list, istart=0, nsavc=1000, title="synthetic",
              cell=(100.0, 0.0, 100.0, 0.0, 0.0, 100.0)):
    """Write a NAMD-style DCD. coords_list is a list of (natoms,3) arrays; cell is the
    unit cell as NAMD stores it (h11 h12 h22 h13 h23 h33), a cube of 100 A by default."""
    nframes = len(coords_list)
    natoms = len(coords_list[0])
    titles = title.encode("ascii").ljust(80)
    tl = 4 + 80
    buf = bytearray()
    buf += struct.pack("<i", 84)
    # the control block as NAMD writes it: icntrl[10] = 1 says every frame carries a
    # unit cell and icntrl[19] = 24 marks the current title layout. Left at zero they
    # make strict readers such as MDAnalysis take the file for an old-style DCD and
    # reject it.
    buf += b"CORD" + struct.pack("<20i", nframes, istart, nsavc, istart + nframes * nsavc,
                                 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 24)
    buf += struct.pack("<i", 84)
    buf += struct.pack("<i", tl) + struct.pack("<i", 1) + titles + struct.pack("<i", tl)
    buf += struct.pack("<i", 4) + struct.pack("<i", natoms) + struct.pack("<i", 4)
    for coords in coords_list:
        buf += struct.pack("<i", 48)
        # NAMD order: h11 h12 h22 h13 h23 h33
        buf += struct.pack("<6d", *cell)
        buf += struct.pack("<i", 48)
        for d in range(3):
            data = np.asarray(coords, dtype="<f4")[:, d].tobytes()
            buf += struct.pack("<i", len(data)) + data + struct.pack("<i", len(data))
    with open(path, "wb") as fh:
        fh.write(bytes(buf))
    return natoms


def write_psf(path, atoms, bonds=()):
    """atoms: list of (resid, resname, name, atype, charge, mass)."""
    with open(path, "w", encoding="ascii", newline="\n") as fh:
        fh.write("PSF\n\n       1 !NTITLE\n REMARKS synthetic\n\n")
        fh.write(f"{len(atoms):8d} !NATOM\n")
        for i, (resid, resname, name, atype, q, m) in enumerate(atoms, 1):
            # CHARMM's standard column layout (I8,1X,A4,1X,A4,1X,A4,1X,A4,1X,A4,1X,
            # 2G14.6,I8): readers that cut the line by column, such as MDAnalysis,
            # get the right fields, and NAMD, which splits on whitespace, accepts it
            fh.write(f"{i:8d} {'S':<4s} {resid:4d} {resname:<4s} {name:<4s} {atype:<4s} "
                     f"{q:14.6f}{m:14.4f}{0:8d}\n")
        fh.write(f"\n{len(bonds):8d} !NBOND\n")
        line = []
        for a, b in bonds:
            line.append(f"{a:8d}{b:8d}")
            if len(line) == 4:
                fh.write("".join(line) + "\n")
                line = []
        if line:
            fh.write("".join(line) + "\n")
        # every PSF section in its standard order, even the empty ones: strict
        # readers such as MDAnalysis stop at the first missing section
        fh.write("\n       0 !NTHETA: angles\n")
        fh.write("\n       0 !NPHI: dihedrals\n")
        fh.write("\n       0 !NIMPHI: impropers\n")
        fh.write("\n       0 !NDON: donors\n")
        fh.write("\n       0 !NACC: acceptors\n")
        fh.write("\n       0 !NNB\n")


def write_pdb(path, atoms, cryst=None):
    with open(path, "w", encoding="ascii", newline="\n") as fh:
        if cryst:
            fh.write("CRYST1%9.3f%9.3f%9.3f%7.2f%7.2f%7.2f P 1           1\n" % cryst)
        for i, (name, resname, resid, x, y, z) in enumerate(atoms, 1):
            fh.write("ATOM  %5d %-4s %-3s A%4d    %8.3f%8.3f%8.3f  1.00  0.00\n"
                     % (i, name, resname, resid, x, y, z))
        fh.write("END\n")


def write_xsc(path, step, a=100.0, b=100.0, c=100.0, origin=(50.0, 50.0, 50.0)):
    with open(path, "w", encoding="ascii", newline="\n") as fh:
        fh.write("# NAMD extended system configuration restart file\n")
        fh.write("#$LABELS step a_x a_y a_z b_x b_y b_z c_x c_y c_z o_x o_y o_z s_x s_y s_z s_u s_v s_w\n")
        fh.write(f"{step} {a} 0 0 0 {b} 0 0 0 {c} {origin[0]} {origin[1]} {origin[2]} "
                 "0 0 0 0 0 0\n")


class ToolCase(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.dir = self.tmp.name

    def tearDown(self):
        # run addCleanup callbacks (e.g. open Dcd handles) before the directory
        # they live in is removed -- on Windows an open handle blocks removal
        self.doCleanups()
        self.tmp.cleanup()

    def p(self, name):
        return os.path.join(self.dir, name)


class TestDcd(ToolCase):
    def test_roundtrip(self):
        coords = np.array([[0.0, 0.0, 0.0], [1.0, 2.0, 3.0], [-4.0, 5.0, -6.0]], dtype="f4")
        frames = [coords, coords + 1.0, coords + 2.0]
        natoms = write_dcd(self.p("t.dcd"), frames, istart=500, nsavc=250)
        d = namdlib.Dcd(self.p("t.dcd"))
        try:
            self.assertEqual(d.natoms, natoms)
            self.assertEqual(d.frames, 3)
            self.assertEqual(d.istart, 500)
            self.assertEqual(d.nsavc, 250)
            for i in range(3):
                got, cell = d.frame(i)
                np.testing.assert_allclose(got, frames[i], atol=1e-4)
                np.testing.assert_allclose(np.diag(cell), [100.0, 100.0, 100.0])
        finally:
            d.close()

    def test_partial_trailing_frame_is_reported(self):
        coords = np.zeros((4, 3), dtype="f4")
        write_dcd(self.p("t.dcd"), [coords, coords])
        with open(self.p("t.dcd"), "ab") as fh:
            fh.write(b"\0" * 100)
        d = namdlib.Dcd(self.p("t.dcd"))
        try:
            self.assertEqual(d.frames, 2)
            self.assertGreater(d.partial_bytes, 0)
        finally:
            d.close()

    def test_frame_index_subset(self):
        coords = np.arange(30, dtype="f4").reshape(10, 3)
        write_dcd(self.p("t.dcd"), [coords])
        d = namdlib.Dcd(self.p("t.dcd"))
        try:
            got, _ = d.frame(0, indices=np.array([0, 5, 9]))
            np.testing.assert_allclose(got, coords[[0, 5, 9]], atol=1e-4)
        finally:
            d.close()

    def test_frame_bytes_matches_written_size(self):
        coords = np.zeros((7, 3), dtype="f4")
        write_dcd(self.p("t.dcd"), [coords, coords])
        d = namdlib.Dcd(self.p("t.dcd"))
        try:
            self.assertEqual(d.frame_bytes, namdlib.frame_bytes_for(7))
        finally:
            d.close()


class TestOtherReaders(ToolCase):
    def test_psf(self):
        atoms = [(1, "LIG", "C1", "CG2R61", -0.1, 12.011),
                 (1, "LIG", "C2", "CG2R61", 0.1, 12.011),
                 (2, "LIG", "C1", "CG2R61", -0.1, 12.011)]
        write_psf(self.p("a.psf"), atoms, bonds=[(0, 1)])
        n, parsed = namdlib.read_psf(self.p("a.psf"))
        self.assertEqual(n, 3)
        self.assertEqual(parsed[0]["name"], "C1")
        self.assertEqual(parsed[2]["resid"], 2)
        self.assertAlmostEqual(parsed[1]["charge"], 0.1)

    def test_pdb_box(self):
        write_pdb(self.p("a.pdb"), [("C1", "LIG", 1, 1.0, 2.0, 3.0)],
                  cryst=(10.0, 20.0, 30.0, 90.0, 90.0, 90.0))
        box = namdlib.read_pdb_box(self.p("a.pdb"))
        self.assertEqual(box[:3], (10.0, 20.0, 30.0))

    def test_xsc(self):
        write_xsc(self.p("a.xsc"), step=123456, a=11.0, b=12.0, c=13.0)
        xs = namdlib.read_xsc(self.p("a.xsc"))
        self.assertEqual(xs["step"], 123456)
        np.testing.assert_allclose(np.diag(xs["cell"]), [11.0, 12.0, 13.0])


class TestGeometry(ToolCase):
    def test_minimum_image_wraps_into_half_box(self):
        cell = np.diag([10.0, 10.0, 10.0])
        d = namdlib.minimum_image(np.array([9.0, -9.0, 0.0]), cell)
        np.testing.assert_allclose(d, [-1.0, 1.0, 0.0])

    def test_unwrap_molecule_stays_in_global_frame(self):
        """Regression: unwrap used to re-centre each molecule on its own first atom,
        which destroyed all inter-molecular distances."""
        cell = np.diag([100.0, 100.0, 100.0])
        # a molecule straddling the boundary: atoms at x = 99 and x = 1
        mol = np.array([[99.0, 50.0, 50.0], [1.0, 50.0, 50.0]])
        out = namdlib.unwrap_molecule(mol, cell)
        # internally it must be whole: the two atoms 2 A apart, not 98
        self.assertAlmostEqual(float(np.linalg.norm(out[1] - out[0])), 2.0, places=3)
        # and it must stay near its own position, not be moved to the origin
        self.assertGreater(float(np.mean(np.abs(out[:, 0]))), 50.0)

    def test_unwrap_keeps_molecules_apart(self):
        cell = np.diag([100.0, 100.0, 100.0])
        a = namdlib.unwrap_molecule(np.array([[10.0, 10.0, 10.0], [11.0, 10.0, 10.0]]), cell)
        b = namdlib.unwrap_molecule(np.array([[70.0, 70.0, 70.0], [71.0, 70.0, 70.0]]), cell)
        dist = float(np.linalg.norm(a.mean(axis=0) - b.mean(axis=0)))
        self.assertGreater(dist, 30.0)


class TestHelpers(unittest.TestCase):
    def test_frame_bytes_for(self):
        self.assertEqual(namdlib.frame_bytes_for(10), 56 + 3 * (8 + 40))

    def test_trajectory_bytes_scales_with_ns(self):
        one = namdlib.trajectory_bytes(1000, 10.0, 10.0)
        two = namdlib.trajectory_bytes(1000, 20.0, 10.0)
        self.assertAlmostEqual(two / one, 2.0, places=6)

    def test_human_bytes(self):
        self.assertIn("GB", namdlib.human_bytes(5 * 1024 ** 3))


if __name__ == "__main__":
    unittest.main(verbosity=2)

class TestMultiDcd(ToolCase):
    """Multi-segment trajectories: ordering, overlap trim, gap reporting."""

    DT = 0.002  # ps per step (2 fs)

    def _seg(self, name, istart, nsavc, nframes, natoms=4):
        rng = np.random.default_rng(istart + 1)
        frames = [rng.uniform(0, 50, (natoms, 3)) for _ in range(nframes)]
        path = self.p(name)
        write_dcd(path, frames, istart=istart, nsavc=nsavc)
        return frames

    def test_segments_are_ordered_and_timed_by_step(self):
        a = self._seg("a.dcd", istart=0, nsavc=1000, nframes=3)      # steps 0,1000,2000
        b = self._seg("b.dcd", istart=3000, nsavc=1000, nframes=3)   # steps 3000..5000
        m = namdlib.MultiDcd([self.p("b.dcd"), self.p("a.dcd")], dt_ps=self.DT)
        self.addCleanup(m.close)
        self.assertEqual(m.nframes, 6)          # given out of order, still sorted
        self.assertEqual([round(t, 6) for t in m.times_ps()],
                         [0.0, 2.0, 4.0, 6.0, 8.0, 10.0])
        self.assertEqual(m.dropped, [])
        self.assertEqual(m.gaps, [])
        # frame() reads through to the right segment
        coords, _cell = m.frame(3)
        self.assertTrue(np.allclose(coords, b[0], atol=1e-4))

    def test_overlap_frames_are_trimmed(self):
        self._seg("a.dcd", istart=0, nsavc=1000, nframes=3)     # covers 0..2000
        self._seg("b.dcd", istart=1500, nsavc=1000, nframes=3)  # 1500 dropped, 2500/3500 kept
        m = namdlib.MultiDcd([self.p("a.dcd"), self.p("b.dcd")], dt_ps=self.DT)
        self.addCleanup(m.close)
        self.assertEqual(m.nframes, 5)
        self.assertEqual(m.dropped, [("b.dcd", 1)])
        self.assertEqual(m.gaps, [])
        self.assertAlmostEqual(m.times_ps()[-1], 3500 * self.DT, places=6)

    def test_gap_between_segments_is_reported(self):
        self._seg("a.dcd", istart=0, nsavc=1000, nframes=3)     # ends at 2000
        self._seg("b.dcd", istart=5000, nsavc=1000, nframes=2)
        m = namdlib.MultiDcd([self.p("a.dcd"), self.p("b.dcd")], dt_ps=self.DT)
        self.addCleanup(m.close)
        self.assertEqual(m.gaps, [(2000 * self.DT / 1000.0, 5000 * self.DT / 1000.0)])
        self.assertEqual(m.nframes, 5)

    def test_fully_covered_segment_is_noted_and_skipped(self):
        self._seg("a.dcd", istart=0, nsavc=1000, nframes=5)     # covers 0..4000
        self._seg("c.dcd", istart=1000, nsavc=1000, nframes=2)  # inside a's range
        m = namdlib.MultiDcd([self.p("a.dcd"), self.p("c.dcd")], dt_ps=self.DT)
        self.addCleanup(m.close)
        self.assertEqual(m.nframes, 5)
        self.assertEqual(m.dropped, [("c.dcd", 2)])

    def test_vmd_exports_chain_in_given_order_with_frame_ps(self):
        self._seg("v1.dcd", istart=0, nsavc=1, nframes=2)       # nsavc=1: VMD style
        self._seg("v2.dcd", istart=0, nsavc=1, nframes=2)
        m = namdlib.MultiDcd([self.p("v1.dcd"), self.p("v2.dcd")], dt_ps=self.DT, frame_ps=100.0)
        self.addCleanup(m.close)
        self.assertFalse(m.stepped)
        self.assertEqual(m.times_ps(), [0.0, 100.0, 200.0, 300.0])

    def test_mixing_stepped_and_stepless_is_rejected(self):
        self._seg("a.dcd", istart=0, nsavc=1000, nframes=2)
        self._seg("v.dcd", istart=0, nsavc=1, nframes=2)
        with self.assertRaises(SystemExit):
            namdlib.MultiDcd([self.p("a.dcd"), self.p("v.dcd")], dt_ps=self.DT)

    def test_atom_count_mismatch_is_rejected(self):
        self._seg("a.dcd", istart=0, nsavc=1000, nframes=2, natoms=4)
        self._seg("b.dcd", istart=3000, nsavc=1000, nframes=2, natoms=8)
        with self.assertRaises(SystemExit):
            namdlib.MultiDcd([self.p("a.dcd"), self.p("b.dcd")], dt_ps=self.DT)

    def test_describe_is_quiet_for_a_single_clean_file(self):
        self._seg("a.dcd", istart=0, nsavc=1000, nframes=3)
        m = namdlib.MultiDcd([self.p("a.dcd")], dt_ps=self.DT)
        self.addCleanup(m.close)
        self.assertEqual(m.describe(), "")
        self.assertAlmostEqual(m.uniform_ps_per_frame(), 2.0, places=6)

    def test_mixed_spacing_is_reported_as_non_uniform(self):
        self._seg("a.dcd", istart=0, nsavc=1000, nframes=3)      # 2 ps apart
        self._seg("b.dcd", istart=50000, nsavc=5000, nframes=2)  # 10 ps apart
        m = namdlib.MultiDcd([self.p("a.dcd"), self.p("b.dcd")], dt_ps=self.DT)
        self.addCleanup(m.close)
        self.assertIsNone(m.uniform_ps_per_frame())
        self.assertIn("gap", m.describe())


class TestWindowCadence(unittest.TestCase):
    """Mixed frame spacing inside a selection: detect it, thin it, or quantify it."""

    FINE = [k * 0.01 for k in range(401)]            # 0 -> 4.00 ns at 10 ps
    COARSE = [4.09 + k * 0.1 for k in range(57)]     # 4.09 -> 9.69 ns at 100 ps

    def test_uniform_window(self):
        cad = namdlib.window_cadence(self.FINE)
        self.assertFalse(cad["mixed"])
        self.assertEqual(cad["cadence"], 0.01)
        self.assertEqual(namdlib.spacing_label([t * 1000 for t in self.FINE]), "10.0 ps apart")

    def test_mixed_window(self):
        t = self.FINE + self.COARSE
        cad = namdlib.window_cadence(t)
        self.assertTrue(cad["mixed"])
        self.assertEqual(cad["regular"], [0.01, 0.1])
        self.assertEqual(cad["cadence"], 0.1)
        self.assertEqual(namdlib.spacing_label([x * 1000 for x in t]), "mixed spacing")

    def test_one_junction_gap_is_not_a_weighting_problem(self):
        # a single restart junction inside an otherwise 10 ps window
        t = [k * 0.01 for k in range(50)] + [0.53 + k * 0.01 for k in range(50)]
        cad = namdlib.window_cadence(t)
        self.assertFalse(cad["mixed"])
        self.assertEqual(cad["cadence"], 0.01)

    def test_short_coarse_tail_is_not_mixed(self):
        # one lone coarse spacing has no weight to bias anything with
        t = [k * 0.01 for k in range(50)] + [0.59]
        cad = namdlib.window_cadence(t)
        self.assertFalse(cad["mixed"])
        self.assertEqual(cad["cadence"], 0.01)

    def test_labels_for_degenerate_windows(self):
        self.assertEqual(namdlib.spacing_label([5.0]), "spacing unknown")
        self.assertEqual(namdlib.spacing_label([0.0, 1.0, 4.0, 12.0]), "irregular spacing")

    def test_thin_keeps_frames_one_cadence_apart(self):
        t = self.FINE + self.COARSE
        keep = namdlib.thin_to_cadence(t, 0.1, 0.01)
        self.assertEqual(keep[-1], len(t) - 1)
        kept = [t[k] for k in keep]
        # 0.0, 0.1 .. 4.0 from the fine part, then every coarse frame from 4.19
        self.assertEqual(len(keep), 41 + 56)
        gaps = [round(b - a, 6) for a, b in zip(kept, kept[1:])]
        self.assertEqual(sorted(set(gaps)), [0.1, 0.19])       # 4.0 -> 4.19 is the junction
        self.assertEqual(gaps.count(0.19), 1)

    def test_thin_always_keeps_the_last_frame(self):
        t = [k * 0.01 for k in range(26)]                    # ends at 0.25
        keep = namdlib.thin_to_cadence(t, 0.1, 0.01)
        self.assertEqual(keep, [0, 10, 20, 25])

    def test_thin_is_a_noop_without_a_cadence(self):
        t = [0.0, 0.01, 0.02]
        self.assertEqual(namdlib.thin_to_cadence(t, None, 0.01), [0, 1, 2])
        self.assertEqual(namdlib.thin_to_cadence([0.0], 0.1, 0.01), [0])

    def test_even_out_thins_by_default(self):
        t = self.FINE + self.COARSE
        keep, note = namdlib.even_out_spacing([x * 1000 for x in t], ["a"] * 401 + ["b"] * 57,
                                              False)
        self.assertEqual(len(keep), 97)
        self.assertIn("10/100 ps", note)
        self.assertIn("thinned", note)
        self.assertIn("458 -> 97 frames", note)

    def test_even_out_quantifies_the_bias_when_kept(self):
        t = self.FINE + self.COARSE
        keep, note = namdlib.even_out_spacing([x * 1000 for x in t], ["a"] * 401 + ["b"] * 57,
                                              True)
        self.assertIsNone(keep)
        self.assertIn("kept as requested", note)
        self.assertIn("lean toward the finely sampled part", note)
        # the fine segment: 4.045 ns of 9.69 ns is 42% of the time, 401 of 458 frames 88%
        self.assertIn("a covers 42% of the time with 88% of the frames", note)
        self.assertIn("b covers 58% of the time with 12% of the frames", note)

    def test_even_out_leaves_uniform_and_untimed_windows_alone(self):
        self.assertEqual(namdlib.even_out_spacing([0.0, 1.0, 2.0], ["a"] * 3, False), (None, ""))
        self.assertEqual(namdlib.even_out_spacing([None, None], ["a"] * 2, False), (None, ""))

    def test_segment_shares_add_up(self):
        t = self.FINE + self.COARSE
        names = ["a"] * 401 + ["b"] * 57
        shares = namdlib.segment_shares(t, names)
        self.assertAlmostEqual(sum(s[1] for s in shares), 1.0, places=9)
        self.assertAlmostEqual(sum(s[2] for s in shares), 1.0, places=9)
        self.assertEqual([s[0] for s in shares], ["a", "b"])


class TestBoxTilt(unittest.TestCase):
    def test_a_rectangular_box_has_no_tilt(self):
        self.assertEqual(namdlib.box_tilt(np.diag([100.0, 80.0, 120.0])), 0.0)

    def test_a_sheared_box_reports_how_far_its_angles_leave_90(self):
        # the b vector turned by 10 deg away from the y axis, inside the xy plane:
        # B = (80 sin 10, 80 cos 10, 0) sits in the second column of the cell matrix
        t = np.radians(10.0)
        cell = np.array([[100.0, 80.0 * np.sin(t), 0.0],
                         [0.0, 80.0 * np.cos(t), 0.0],
                         [0.0, 0.0, 120.0]])
        self.assertAlmostEqual(namdlib.box_tilt(cell), 10.0, places=6)
