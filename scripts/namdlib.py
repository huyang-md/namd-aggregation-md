# namd-aggregation-md -- NAMD small-molecule self-assembly analysis
# Copyright (C) 2026 huyang-md
#
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with this program.  If not, see <https://www.gnu.org/licenses/>.

"""Shared readers for NAMD/CHARMM-GUI systems: PSF, PDB, DCD, XSC.

No external MD packages are required; only numpy.
"""
from __future__ import annotations

import os
import re
import struct

import numpy as np

DT_PS = {"timestep": 2.0}  # fs; overridden per case


# --------------------------------------------------------------------------- #
# PSF
# --------------------------------------------------------------------------- #
def read_psf(path):
    """Return (natoms, [atom dict]) from a CHARMM/XPLOR PSF."""
    with open(path, "r", errors="replace") as fh:
        lines = fh.readlines()
    header = None
    for i, line in enumerate(lines):
        if "!NATOM" in line:
            header = i
            break
    if header is None:
        raise ValueError(f"{path}: no !NATOM block")
    natoms = int(lines[header].split()[0])
    atoms = []
    for line in lines[header + 1: header + 1 + natoms]:
        p = line.split()
        if len(p) < 8:
            continue
        atoms.append(
            dict(
                serial=int(p[0]),
                segid=p[1],
                resid=int(p[2]),
                resname=p[3],
                name=p[4],
                atype=p[5],
                charge=float(p[6]),
                mass=float(p[7]),
            )
        )
    if len(atoms) != natoms:
        raise ValueError(f"{path}: header says {natoms} atoms, parsed {len(atoms)}")
    return natoms, atoms


# --------------------------------------------------------------------------- #
# PDB
# --------------------------------------------------------------------------- #
def read_pdb_box(path):
    """Return (a, b, c, alpha, beta, gamma) from the CRYST1 record, or None."""
    with open(path, "r", errors="replace") as fh:
        for line in fh:
            if line.startswith("CRYST1"):
                return (
                    float(line[6:15]), float(line[15:24]), float(line[24:33]),
                    float(line[33:40]), float(line[40:47]), float(line[47:54]),
                )
            if line.startswith(("ATOM", "HETATM")) and not line.startswith("CRYST1"):
                continue
    return None


def read_pdb_atoms(path):
    """Return [(name, resname, resid, x, y, z)] for the first model."""
    out = []
    with open(path, "r", errors="replace") as fh:
        for line in fh:
            if line.startswith(("ATOM", "HETATM")):
                out.append((
                    line[12:16].strip(), line[17:20].strip(), int(line[22:26]),
                    float(line[30:38]), float(line[38:46]), float(line[46:54]),
                ))
            elif line.startswith("ENDMDL"):
                break
    return out


# --------------------------------------------------------------------------- #
# NAMD extended system restart (.xsc)
# --------------------------------------------------------------------------- #
def read_xsc(path):
    """Return dict(step=int, cell=3x3 array, origin=array) from a NAMD .xsc file."""
    with open(path, "r", errors="replace") as fh:
        for line in fh:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            p = s.split()
            if len(p) < 7:
                continue
            vals = [float(x) for x in p]
            step = int(vals[0])
            v = np.array(vals[1:])
            cell = np.array([v[0:3], v[3:6], v[6:9]])
            origin = v[9:12]
            return dict(step=step, cell=cell, origin=origin)
    raise ValueError(f"{path}: no data line")


# --------------------------------------------------------------------------- #
# DCD (NAMD / CHARMM binary trajectory)
# --------------------------------------------------------------------------- #
class Dcd:
    """Random-access reader for NAMD DCD trajectories.

    Frame layout (little endian):
        int 48 | 6 x float64 unit cell | int 48
        then, per dimension: int (4*natoms) | natoms x float32 | int (4*natoms)
    """

    def __init__(self, path):
        self.path = path
        self.size = os.path.getsize(path)
        with open(path, "rb") as fh:
            head = fh.read(4)
            if len(head) < 4:
                raise ValueError(f"{path}: empty file")
            first_len = struct.unpack("<i", head)[0]
            if first_len != 84:
                raise ValueError(f"{path}: not a NAMD DCD (record 0 length {first_len})")
            fh.seek(4)
            block = fh.read(84)
            if block[:4] != b"CORD":
                raise ValueError(f"{path}: first record is not CORD ({block[:4]!r})")
            self.nset, self.istart, self.nsavc, self.nstep = struct.unpack("<4i", block[4:20])
            fh.seek(92)
            struct.unpack("<i", fh.read(4))
            ntitle = struct.unpack("<i", fh.read(4))[0]
            fh.seek(100 + ntitle * 80 + 4)
            alen = struct.unpack("<i", fh.read(4))[0]
            self.natoms = struct.unpack("<i", fh.read(4))[0]
            fh.seek(100 + ntitle * 80 + 4 + 4 + 4 + alen)
            self.data_start = fh.tell()
            # Trajectories written by VMD may omit the 48-byte unit-cell record,
            # in which case a frame starts straight at the x-coordinate record.
            probe = fh.read(4)
            self.has_cell = len(probe) == 4 and struct.unpack("<i", probe)[0] == 48
        self.ntitle = ntitle
        self.frame_bytes = ((56 if self.has_cell else 0)
                            + 3 * (8 + 4 * self.natoms))
        avail = self.size - self.data_start
        self.frames = max(0, avail // self.frame_bytes)
        self.partial_bytes = max(0, avail - self.frames * self.frame_bytes)
        self._fh = open(path, "rb")

    # -- helpers ----------------------------------------------------------- #
    def close(self):
        try:
            self._fh.close()
        except Exception:
            pass

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        self.close()

    def _read_cell(self, pos):
        """Parse the unit-cell record.

        NAMD writes it as 6 float64 values holding the upper triangle of the cell
        matrix (h11 h12 h22 h13 h23 h33); CHARMM-style writers may use 9. Both are
        handled. Orthorhombic boxes come out diagonal, which is the common case.
        """
        if not self.has_cell:
            return None
        fh = self._fh
        fh.seek(pos)
        reclen = struct.unpack("<i", fh.read(4))[0]
        raw = fh.read(reclen)
        fh.read(4)
        if reclen == 72:
            cell = np.frombuffer(raw, dtype="<f8").reshape(3, 3).copy()
        elif reclen == 48:
            v = np.frombuffer(raw, dtype="<f8")
            cell = np.array([[v[0], v[1], v[3]],
                             [0.0, v[2], v[4]],
                             [0.0, 0.0, v[5]]], dtype=float)
        else:
            raise ValueError(f"{self.path}: unexpected unit-cell record length {reclen}")
        return cell

    def cell(self, i):
        return self._read_cell(self.data_start + i * self.frame_bytes)

    def frame(self, i, indices=None):
        """Return (coords[n,3] float32, cell 3x3 or None) for frame i."""
        if i < 0:
            i += self.frames
        if not (0 <= i < self.frames):
            raise IndexError(f"frame {i} out of range (0..{self.frames - 1})")
        pos = self.data_start + i * self.frame_bytes
        cell = self._read_cell(pos)
        n = self.natoms
        out = np.empty((len(indices) if indices is not None else n, 3), dtype=np.float32)
        fh = self._fh
        base = pos + (56 if self.has_cell else 0)
        for d in range(3):
            fh.seek(base + d * (8 + 4 * n) + 4)
            block = np.frombuffer(fh.read(4 * n), dtype="<f4")
            out[:, d] = block if indices is None else block[indices]
        return out, cell

    def frames_range(self, indices=None, stride=1, start=0, stop=None):
        stop = self.frames if stop is None else min(stop, self.frames)
        for i in range(start, stop, max(1, stride)):
            yield i, *self.frame(i, indices)


class MultiDcd:
    """One system's trajectory split over several DCD files, as one timeline.

    Segments carrying step information (nsavc > 1) are ordered by their first
    step, frames repeating an already-covered step are dropped (a restart
    rewrites the boundary frame), and a hole is reported as a gap when the
    next segment starts beyond one frame spacing of the coarser cadence --
    i.e. when simulation time, not merely a frame, went unrecorded.
    inspect_traj.py prints the raw coverage holes, which is the stricter view.
    Files without step information (VMD exports) can only be chained in the
    order given; the caller then supplies the frame spacing via frame_ps.

    Attributes:
        frames    list of (segment, local_index, time_ps or None)
        stepped   True when every segment carries usable step numbers
        dropped   [(basename, n_frames)] trimmed as overlap, incl. fully covered files
        gaps      [(from_ns, to_ns)] holes between segments
        natoms    atom count (identical across segments, enforced)
    """

    def __init__(self, paths, dt_ps=0.002, frame_ps=None):
        if not paths:
            raise SystemExit("no trajectory files given")
        self.segments = [Dcd(p) for p in paths]
        try:
            natoms = {s.natoms for s in self.segments}
            if len(natoms) != 1:
                raise SystemExit(f"segments disagree on atom count: {sorted(natoms)}")
            self.natoms = natoms.pop()
            self.stepped = all(s.nsavc and s.nsavc > 1 for s in self.segments)
            if not self.stepped and any(s.nsavc and s.nsavc > 1 for s in self.segments):
                raise SystemExit("cannot mix step-carrying DCDs with VMD exports that "
                                 "have none; analyse them separately")

            self.frames = []          # (segment, local index, time_ps or None)
            self.dropped = []
            self.gaps = []
            if self.stepped:
                covered = None        # last step kept so far
                covered_nsavc = 1     # cadence of the segment that wrote it
                for seg in sorted(self.segments, key=lambda s: s.istart):
                    prev_covered, prev_nsavc = covered, covered_nsavc
                    kept = []
                    for i in range(seg.frames):
                        step = seg.istart + i * seg.nsavc
                        if covered is not None and step <= covered:
                            continue
                        kept.append((i, step))
                        covered = step
                        covered_nsavc = seg.nsavc
                    if seg.frames - len(kept):
                        self.dropped.append((os.path.basename(seg.path),
                                             seg.frames - len(kept)))
                    if not kept:
                        continue
                    if prev_covered is not None:
                        first = kept[0][1]
                        # a gap means simulation time, not just one frame, went
                        # unrecorded: the next start must sit beyond one spacing
                        # of the coarser cadence
                        if first > prev_covered + max(prev_nsavc, seg.nsavc):
                            self.gaps.append((prev_covered * dt_ps / 1000.0,
                                              first * dt_ps / 1000.0))
                    self.frames.extend((seg, i, step * dt_ps)
                                       for i, step in kept)
            else:
                k = 0
                for seg in self.segments:
                    for i in range(seg.frames):
                        t = k * frame_ps if frame_ps else None
                        self.frames.append((seg, i, t))
                        k += 1
        except BaseException:
            self.close()
            raise

    # -- Dcd-compatible surface ------------------------------------------- #
    @property
    def nframes(self):
        return len(self.frames)

    @property
    def has_cell(self):
        return all(s.has_cell for s in self.segments)

    def frame(self, k, indices=None):
        """Return (coords, cell) for combined-frame index k."""
        seg, i, _t = self.frames[k]
        return seg.frame(i, indices)

    def times_ps(self):
        return [t for _seg, _i, t in self.frames]

    def uniform_ps_per_frame(self):
        """The common frame spacing, or None when it is mixed/unknown."""
        ts = [t for _s, _i, t in self.frames]
        if len(ts) < 2 or any(t is None for t in ts):
            return None
        diffs = {round(b - a, 9) for a, b in zip(ts, ts[1:])}
        return diffs.pop() if len(diffs) == 1 else None

    def segment_names(self):
        return [os.path.basename(s.path) for s in self.segments]

    def describe(self):
        """One-line human summary of the merge, '' for a single clean file."""
        if len(self.segments) < 2:
            return ""
        bits = [f"{len(self.segments)} files, {self.nframes:,} frames kept"]
        if self.dropped:
            bits.append(", ".join(f"{n} dropped from {b}" for b, n in self.dropped))
        if self.gaps:
            bits.append("; ".join(f"gap {a:.2f}->{b:.2f} ns" for a, b in self.gaps))
        return ", ".join(bits)

    def close(self):
        for s in self.segments:
            s.close()

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        self.close()


# --------------------------------------------------------------------------- #
# Frame spacing of a selection
# --------------------------------------------------------------------------- #
def window_cadence(times_ns):
    """Describe the frame spacing of a selection, from its frame times in ns.

    Returns a dict with
      regular  sorted spacings (ns) that occur at least twice
      cadence  the coarsest regular spacing, or None when none is regular
      mixed    True when two or more regular spacings coexist
    A spacing that occurs once -- the junction between two restart segments --
    is neither regular nor a weighting problem: what biases per-frame averages
    is a whole segment sampled at a different cadence from its neighbour.
    """
    counts = {}
    for a, b in zip(times_ns, times_ns[1:]):
        key = round(b - a, 4)
        counts[key] = counts.get(key, 0) + 1
    regular = sorted(s for s, c in counts.items() if c >= 2)
    return {"regular": regular,
            "cadence": regular[-1] if regular else None,
            "mixed": len(regular) > 1}


def thin_to_cadence(times_ns, cadence_ns, finest_ns):
    """Indices to keep so that consecutive kept frames are about cadence_ns apart.

    Greedy: a frame is kept once it sits at least cadence minus half the finest
    regular spacing from the last kept one, so every kept frame stands for the
    same amount of time. The final frame is always kept -- "final" in a summary
    has to mean the last frame of the window.
    """
    n = len(times_ns)
    if not cadence_ns or n < 2:
        return list(range(n))
    tol = 0.5 * finest_ns
    keep = [0]
    last = times_ns[0]
    for k in range(1, n):
        if times_ns[k] - last >= cadence_ns - tol:
            keep.append(k)
            last = times_ns[k]
    if keep[-1] != n - 1:
        keep.append(n - 1)
    return keep


def segment_shares(times_ns, names):
    """How much of a selection's time, and of its frames, each segment holds.

    Returns [(name, time_share, frame_share)] ordered by first appearance. Time
    is shared out trapezoid-wise -- each frame owns half the gap to either
    neighbour -- so the time shares add up to the window length.
    """
    n = len(times_ns)
    weights = []
    for k in range(n):
        lo = times_ns[k - 1] if k else times_ns[k]
        hi = times_ns[k + 1] if k + 1 < n else times_ns[k]
        weights.append(0.5 * (hi - lo))
    total = sum(weights) or 1.0
    order, acc = [], {}
    for name, w in zip(names, weights):
        if name not in acc:
            order.append(name)
            acc[name] = [0.0, 0]
        acc[name][0] += w
        acc[name][1] += 1
    return [(name, acc[name][0] / total, acc[name][1] / n) for name in order]


def even_out_spacing(times_ps, names, keep_mixed):
    """Make a selection's frame spacing uniform, or explain why it is not.

    A window that mixes cadences -- a 10 ps segment followed by a 100 ps one --
    makes every per-frame average lean toward the finely sampled part, because
    a frame counts once however much time it represents. By default such a
    window is thinned to its coarsest regular spacing; with keep_mixed every
    frame is analysed and the returned note quantifies the bias instead.
    Returns (indices to keep, or None when nothing was dropped, note).
    """
    if len(times_ps) < 2 or any(t is None for t in times_ps):
        return None, ""
    t = [x / 1000.0 for x in times_ps]
    cad = window_cadence(t)
    if not cad["mixed"]:
        return None, ""
    spacings = "/".join(f"{s * 1000:g}" for s in cad["regular"])
    if keep_mixed:
        shares = "; ".join(f"{n} covers {ts:.0%} of the time with {fs:.0%} of the frames"
                           for n, ts, fs in segment_shares(t, names))
        return None, (f"mixed frame spacing ({spacings} ps) kept as requested -- {shares}; "
                      "per-frame averages lean toward the finely sampled part")
    keep = thin_to_cadence(t, cad["cadence"], cad["regular"][0])
    return keep, (f"mixed frame spacing ({spacings} ps) thinned to the coarsest cadence "
                  f"({cad['cadence'] * 1000:g} ps), {len(t):,} -> {len(keep):,} frames "
                  "(--keep-mixed analyses every frame)")


def spacing_label(times_ps):
    """'100.0 ps apart' for a uniform selection, or why it is not uniform."""
    t = [x / 1000.0 for x in times_ps]
    cad = window_cadence(t)
    if cad["mixed"]:
        return "mixed spacing"
    if cad["cadence"] is None:
        return "spacing unknown" if len(t) < 2 else "irregular spacing"
    return f"{cad['cadence'] * 1000:.1f} ps apart"


# --------------------------------------------------------------------------- #
# Geometry / bookkeeping
# --------------------------------------------------------------------------- #
def frame_bytes_for(natoms):
    return 56 + 3 * (8 + 4 * natoms)


def trajectory_bytes(natoms, ns, ps_per_frame):
    frames = int(round(ns * 1000.0 / ps_per_frame))
    return frames * frame_bytes_for(natoms)


def human_bytes(n):
    for unit in ("B", "KB", "MB", "GB", "TB"):
        if abs(n) < 1024.0 or unit == "TB":
            return f"{n:,.1f} {unit}"
        n /= 1024.0


def minimum_image(delta, cell):
    """Wrap displacement(s) into [-L/2, L/2) for an orthorhombic cell."""
    lengths = np.linalg.norm(cell, axis=1)
    return delta - np.round(delta / lengths) * lengths


def box_tilt(cell):
    """How far the box angles leave 90 degrees; 0.0 for a rectangular box.

    The cell is the upper-triangular matrix the DCD and XSC readers return, whose
    columns are the box vectors: A = (h11, 0, 0), B = (h12, h22, 0), C = (h13, h23, h33).
    Every periodic-boundary operation here treats the box as rectangular, and even the
    box lengths it uses are the lengths of the matrix rows rather than of these vectors.
    A box sheared by a barostat (NAMD's useFlexibleCell) therefore gives distances that
    are only approximate, and the tools warn once this exceeds a tolerance.
    """
    a, b, c = (np.asarray(cell, dtype=float)[:, k] for k in range(3))
    if b[0] == 0.0 and c[0] == 0.0 and c[1] == 0.0:
        return 0.0

    def angle(u, v):
        cos = np.clip(u @ v / (np.linalg.norm(u) * np.linalg.norm(v)), -1.0, 1.0)
        return np.degrees(np.arccos(cos))

    return max(abs(angle(b, c) - 90.0), abs(angle(a, c) - 90.0), abs(angle(a, b) - 90.0))


def unwrap_molecule(x, cell):
    """Return the molecule's atoms in the global frame, made whole across the boundary.

    Atoms are moved by whole box vectors so that they sit within half a box of the
    molecule's first atom. The result stays where the molecule actually is: it must
    not be re-centred on the first atom, or molecules can no longer be compared to
    each other.
    """
    lengths = np.linalg.norm(cell, axis=1)
    ref = x[0]
    d = x - ref
    d -= np.round(d / lengths) * lengths
    return d + ref


def plane(pts):
    """Best-fit plane: return (centroid, unit normal, rms deviation)."""
    c = pts.mean(axis=0)
    _, _, vt = np.linalg.svd(pts - c, full_matrices=False)
    n = vt[2]
    rms = float(np.sqrt((((pts - c) @ n) ** 2).mean()))
    return c, n, rms


NAME_RE = re.compile(r"^[A-Za-z0-9_+\-']+$")


def parse_name_list(text):
    return [t.strip() for t in re.split(r"[,\s]+", text.strip()) if t.strip()]
