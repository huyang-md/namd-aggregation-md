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

"""Cross-check the analysis against an independent implementation.

The tests in tests/ check the skill against itself: synthetic files written and
read by its own code. This script is the second opinion. It reads the same
trajectories with MDAnalysis and recomputes cluster sizes, radii of gyration,
shape descriptors and stacking geometry with algorithms written from scratch
here, sharing no code with scripts/:

  * every atom pair within the cutoff is searched directly, with no centroid
    pre-filter, and clusters are found by breadth-first search;
  * a cluster is unwrapped by walking its contact graph, molecule by molecule;
  * plane normals come from power iteration, not from SVD.

It runs on the synthetic demo cases, so it needs no private data and can run
in CI. Three situations are covered, because each one has broken the tool at
least once: compact clusters (demo.py), a discrete cluster larger than half
the box and a cluster joined to its own periodic image (both built here), and
the stacking geometry of demo_stacking.py.

    python examples/crosscheck_mdanalysis.py

Needs MDAnalysis (pip install mdanalysis) besides numpy. The exit status is 1
when any number disagrees.
"""
from __future__ import annotations

import csv
import json
import os
import shutil
import subprocess
import sys
import tempfile
import warnings

import numpy as np

try:
    import MDAnalysis as mda
    from MDAnalysis.lib.distances import capped_distance, distance_array, minimize_vectors
except ImportError:
    sys.exit("MDAnalysis is not installed: pip install mdanalysis")

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
SCRIPTS = os.path.join(ROOT, "scripts")
sys.path.insert(0, HERE)
import demo  # noqa: E402  -- only for its synthetic PSF/PDB/DCD writers

CUTOFF = 4.0            # the tool's default contact criterion
PLANE_CUTOFF = 12.0     # analyze.py default
LATERAL, STACK, SLIP_THR = 6.0, 8.0, 32.0
DEMO = os.path.join(HERE, "demo-case")
STACKING = os.path.join(HERE, "demo-stacking-case")
COLUMN = os.path.join(HERE, "crosscheck-column-case")
RING = os.path.join(HERE, "crosscheck-ring-case")


# --------------------------------------------------------------------------- #
# the independent algorithms
# --------------------------------------------------------------------------- #
def whole(x, box):
    """Make one molecule whole by pulling its atoms to its centroid."""
    c = x.mean(axis=0)
    for _ in range(4):
        x = c + minimize_vectors(x - c, box)
        c = x.mean(axis=0)
    return x


def normal(pts):
    """Plane normal by power iteration on (tr C * I - C), whose dominant eigenvector is
    the direction of the smallest variance."""
    r = pts - pts.mean(axis=0)
    cov = r.T @ r
    m = np.eye(3) * np.trace(cov) - cov
    v = np.array([0.31, 0.57, 0.76])
    for _ in range(500):
        v2 = m @ v
        v2 /= np.linalg.norm(v2)
        done = abs(v2 @ v) > 1.0 - 1e-14
        v = v2
        if done:
            break
    return v / np.linalg.norm(v)


def contact_edges(pos, molidx, box):
    """Every molecule pair with two atoms within CUTOFF, straight from an atom search."""
    pairs, dists = capped_distance(pos, pos, max_cutoff=CUTOFF, box=box,
                                   return_distances=True)
    pairs = pairs[dists <= CUTOFF + 1e-6]
    mi, mj = molidx[pairs[:, 0]], molidx[pairs[:, 1]]
    both = mi != mj
    return sorted({(int(a), int(b)) if a < b else (int(b), int(a))
                   for a, b in zip(mi[both], mj[both])})


def components(n, edges):
    """Cluster labels and the contact graph, by breadth-first search."""
    adj = [[] for _ in range(n)]
    for a, b in edges:
        adj[a].append(b)
        adj[b].append(a)
    label = -np.ones(n, dtype=int)
    ncomp = 0
    for s in range(n):
        if label[s] >= 0:
            continue
        label[s] = ncomp
        queue = [s]
        while queue:
            k = queue.pop()
            for nb in adj[k]:
                if label[nb] < 0:
                    label[nb] = ncomp
                    queue.append(nb)
        ncomp += 1
    return label, ncomp, adj


def unwrap_cluster(members, mols, cents, adj, edges, box):
    """(atoms, percolating): the cluster unwrapped along its own contacts.

    Each molecule goes to the image whose displacement from the molecule it was
    reached through is the minimum-image vector of that contact. The cluster
    percolates when a contact joins two molecules that are not mutual minimum
    images in this arrangement, i.e. when a cycle of the contact graph winds
    around the box.
    """
    half = np.array(box[:3])

    def mic(v):
        return v - np.round(v / half) * half

    root = members[0]
    placed = {root: mols[root].copy()}
    inside = set(members)
    queue = [root]
    while queue:
        k = queue.pop(0)
        ck = placed[k].mean(axis=0)
        for nb in adj[k]:
            if nb in placed or nb not in inside:
                continue
            placed[nb] = mols[nb] + (ck + mic(cents[nb] - cents[k]) - cents[nb])
            queue.append(nb)
    pl = {m: placed[m].mean(axis=0) for m in placed}
    percolating = any(np.linalg.norm(pl[b] - pl[a] - mic(cents[b] - cents[a])) > 1e-6
                      for a, b in edges if a in pl and b in pl)
    return np.vstack([placed[m] for m in members if m in placed]), bool(percolating)


def recompute(case_dir, traj, resname, ring_names=None):
    """Per-frame cluster and shape results, and the stacking histograms."""
    # The DCD reader opens the file through C stdio, which on Windows takes the name
    # in the ANSI code page: under a directory outside it (a non-ASCII user name, for
    # one) the read fails with a misleading 'premature EOF'. Bare names, read from
    # inside the directory, sidestep every such path.
    cwd = os.getcwd()
    os.chdir(case_dir)
    u = None
    try:
        # MDAnalysis warns about every DCD reader it opens about a change planned for 3.0
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore", message="DCDReader currently makes independent")
            u = mda.Universe("ionized.psf", traj)
        lig = u.select_atoms(f"resname {resname}")
        nres = lig.n_residues
        per = lig.n_atoms // nres
        molidx = lig.resindices - lig.resindices.min()
        ring = None
        if ring_names:
            names = [a.name for a in lig.atoms[:per]]
            ring = np.array([names.index(n) for n in ring_names])

        d_edges = np.arange(0.0, 20.0001, 0.25)
        n_edges = np.arange(0.0, 10.0001, 0.1)
        hist = {"slip": np.zeros(91), "angle": np.zeros(91),
                "distance": np.zeros(len(d_edges) - 1), "stacked_d": np.zeros(len(d_edges) - 1),
                "nearest": np.zeros(len(n_edges) - 1)}
        frames = []
        for ts in u.trajectory:
            box = ts.dimensions.copy()
            pos = lig.positions.astype(np.float64)
            mols = np.array([whole(pos[m * per:(m + 1) * per], box) for m in range(nres)])
            cents = np.array([m.mean(axis=0) for m in mols])

            edges = contact_edges(pos, molidx, box)
            label, ncomp, adj = components(nres, edges)
            big = int(np.argmax(np.bincount(label)))        # labels follow discovery order
            members = [m for m in range(nres) if label[m] == big]
            pts, percolating = unwrap_cluster(members, mols, cents, adj, edges, box)
            r = pts - pts.mean(axis=0)
            ev = np.linalg.eigvalsh((r.T @ r) / len(pts))
            rg = float(np.sqrt(ev.sum()))
            frames.append((ncomp, len(members), nres / ncomp, rg,
                           (ev[2] - 0.5 * (ev[0] + ev[1])) / rg ** 2, (ev[1] - ev[0]) / rg ** 2,
                           1.0 - 3.0 * (ev[0] * ev[1] + ev[1] * ev[2] + ev[2] * ev[0]) / ev.sum() ** 2,
                           percolating))

            if ring is None:
                continue
            rings = np.array([mols[m][ring] for m in range(nres)])
            rc = rings.mean(axis=1)
            normals = np.array([normal(x) for x in rings])
            dm = distance_array(rc, rc, box=box)
            ii, jj = np.where(np.triu(dm < PLANE_CUTOFF, k=1))
            dvec = minimize_vectors(rc[jj] - rc[ii], box)
            cdist = np.linalg.norm(dvec, axis=1)
            proj = np.abs(np.einsum("ij,ij->i", dvec, normals[ii]))
            slip = np.degrees(np.arccos(np.clip(proj / np.maximum(cdist, 1e-9), 0.0, 1.0)))
            ang = np.degrees(np.arccos(np.clip(
                np.abs(np.einsum("ij,ij->i", normals[ii], normals[jj])), -1.0, 1.0)))
            hist["slip"] += np.bincount(np.clip(slip.astype(int), 0, 90), minlength=91)[:91]
            hist["angle"] += np.bincount(np.clip(ang.astype(int), 0, 90), minlength=91)[:91]
            hist["distance"] += np.histogram(proj, bins=d_edges)[0]
            lateral = np.sqrt(np.maximum(cdist ** 2 - proj ** 2, 0.0))
            st = (lateral <= LATERAL) & (cdist <= STACK)
            if st.any():
                hist["stacked_d"] += np.histogram(proj[st], bins=d_edges)[0]
            near = np.full(nres, np.inf)
            np.minimum.at(near, ii, cdist)
            np.minimum.at(near, jj, cdist)
            hist["nearest"] += np.histogram(near[np.isfinite(near)], bins=n_edges)[0]
        return frames, hist
    finally:
        if u is not None:
            u.trajectory.close()
        os.chdir(cwd)


# --------------------------------------------------------------------------- #
# running the skill and reading what it wrote
# --------------------------------------------------------------------------- #
def run(script, args):
    """Run one of the skill's scripts (a bare name lives in scripts/)."""
    path = script if os.path.isabs(script) else os.path.join(SCRIPTS, script)
    r = subprocess.run([sys.executable, path, *args],
                       capture_output=True, text=True, errors="replace")
    if r.returncode != 0:
        sys.exit(f"{os.path.basename(script)} failed:\n{r.stderr[-1500:]}")


def table(path):
    with open(path, encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def counts(path):
    return np.array([float(r["count"]) for r in table(path)])


def check_frames(label, frames, outdir):
    """Compare per-frame cluster sizes and, where the tool writes them, Rg and shape."""
    sizes = table(os.path.join(outdir, "clusters_timeseries.csv"))
    # analyze.py reports cluster sizes but no shape descriptors, only aggregate.py does
    shape_path = os.path.join(outdir, "shape.csv")
    shape = table(shape_path) if os.path.exists(shape_path) else None
    bad = []
    if len(sizes) != len(frames):
        return [f"{label}: {len(frames)} frames independently, {len(sizes)} in the tool's output"]
    if shape is not None and len(shape) != len(frames):
        return [f"{label}: {len(frames)} frames independently, {len(shape)} in shape.csv"]
    for k, (ncomp, largest, mean, rg, asp, acyl, kap, percolating) in enumerate(frames):
        if int(sizes[k]["n_clusters"]) != ncomp:
            bad.append(f"{label} frame {k}: n_clusters {sizes[k]['n_clusters']} vs {ncomp}")
        if int(sizes[k]["largest_cluster"]) != largest:
            bad.append(f"{label} frame {k}: largest cluster {sizes[k]['largest_cluster']} vs {largest}")
        if abs(float(sizes[k]["mean_cluster_size"]) - mean) > 0.0051:
            bad.append(f"{label} frame {k}: mean cluster {sizes[k]['mean_cluster_size']} vs {mean:.3f}")
        if shape is None:
            continue
        if percolating != (shape[k]["shape"] == "percolating"):
            bad.append(f"{label} frame {k}: percolating is {percolating} independently, "
                       f"the tool reports shape '{shape[k]['shape']}'")
        if percolating:
            continue
        for col, mine, tol in (("Rg_A", rg, 0.0051), ("asphericity", asp, 0.000051),
                               ("acylindricity", acyl, 0.000051), ("rel_anisotropy", kap, 0.000051)):
            if abs(float(shape[k][col]) - mine) > tol:
                bad.append(f"{label} frame {k}: {col} {shape[k][col]} vs {mine:.5f}")
    return bad


def check_hist(label, mine, path):
    """Compare one histogram count by count.

    Up to two pairs may sit in a different bin: a pair exactly on a bin edge can
    fall either way. Anything larger means the two disagree.
    """
    theirs = counts(path)
    n = max(len(mine), len(theirs))
    a, b = np.pad(mine, (0, n - len(mine))), np.pad(theirs, (0, n - len(theirs)))
    if a.sum() != b.sum():
        return [f"{label}: {int(b.sum())} pairs in the tool, {int(a.sum())} independently"]
    moved = int(np.abs(a - b).sum())
    return [] if moved <= 2 else [f"{label}: counts differ in {int((a != b).sum())} bins"]


# --------------------------------------------------------------------------- #
# synthetic cases
# --------------------------------------------------------------------------- #
def build(case, centres, n_frames=6, seed=3):
    """A box of 100 A holding eight-atom cube molecules at the given centres."""
    os.makedirs(case, exist_ok=True)
    centres = [np.asarray(c, dtype=float) for c in centres]
    demo._write_psf(os.path.join(case, "ionized.psf"), len(centres))
    base = np.vstack([demo._molecule_atoms(c) for c in centres])
    demo._write_pdb(os.path.join(case, "ionized.pdb"), base)
    rng = np.random.default_rng(seed)
    demo._write_dcd(os.path.join(case, "04_prod.dcd"),
                    [base + rng.normal(0.0, 0.05, base.shape) for _ in range(n_frames)])


def column_centres():
    """24 molecules 4 A apart in a straight line, 6 -> 98 A: one cluster 92 A long in a
    100 A box, longer than half the box but not closed into a ring (the end-to-end
    gap through the boundary is 8 A between centres)."""
    line = [(6.0 + 4.0 * k, 50.0, 50.0) for k in range(24)]
    return line + [(20.0, 85.0, 80.0), (80.0, 20.0, 85.0), (50.0, 85.0, 20.0)]


def ring_centres():
    """25 molecules 4 A apart all around the box, 2 -> 98 A: the last touches the image
    of the first (2 A between centres through the boundary), so the cluster is joined
    to its own periodic image."""
    return [(2.0 + 4.0 * k, 50.0, 50.0) for k in range(25)] + [(50.0, 20.0, 80.0)]


def main():
    if not os.path.exists(os.path.join(DEMO, "04_prod.dcd")):
        run(os.path.join(HERE, "demo.py"), [])
    if not os.path.exists(os.path.join(STACKING, "03_prod.dcd")):
        run(os.path.join(HERE, "demo_stacking.py"), [])
    build(COLUMN, column_centres())
    build(RING, ring_centres())

    work = tempfile.mkdtemp(prefix="crosscheck-")
    problems = []
    n_checked = 0
    try:
        for label, case, resname in (("demo (compact clusters)", DEMO, "DYE"),
                                     ("column (cluster longer than half the box)", COLUMN, "DYE"),
                                     ("ring (cluster joined to its own image)", RING, "DYE")):
            out = os.path.join(work, os.path.basename(case))
            run("aggregate.py", ["--dir", case, "--traj", "04_prod.dcd", "--outdir", out])
            frames, _ = recompute(case, "04_prod.dcd", resname)
            bad = check_frames(label, frames, out)
            n_checked += len(frames)
            problems += bad
            print(f"{'PASS' if not bad else 'DIFFERS'}  {label}: {len(frames)} frames, "
                  f"largest cluster {frames[0][1]} molecules, "
                  f"percolating in {sum(f[7] for f in frames)} frames")
            for line in bad[:8]:
                print("       " + line)

        out = os.path.join(work, "stacking")
        run("analyze.py", ["--dir", STACKING, "--traj", "03_prod.dcd", "--outdir", out])
        ring_names = json.load(open(os.path.join(STACKING, "case.json"), encoding="utf-8"))[
            "analysis"]["plane_groups"]["ring1"]
        frames, hist = recompute(STACKING, "03_prod.dcd", "LIG", ring_names)
        bad = check_frames("stacking", frames, out)
        n_checked += len(frames)
        for key, fname in (("slip", "slip"), ("angle", "angle"), ("distance", "distance"),
                           ("stacked_d", "stacked_d"), ("nearest", "nearest")):
            bad += check_hist(f"stacking {key}", hist[key],
                              os.path.join(out, f"planes_ring1_ring1_{fname}.csv"))
            n_checked += 1
        j = hist["slip"][int(SLIP_THR):].sum() / hist["slip"].sum() * 100
        problems += bad
        print(f"{'PASS' if not bad else 'DIFFERS'}  stacking geometry: {len(frames)} frames, "
              f"{int(hist['slip'].sum())} plane pairs, {j:.1f}% J-type, 5 histograms")
        for line in bad[:8]:
            print("       " + line)
    finally:
        shutil.rmtree(work, ignore_errors=True)

    print(f"\ncross-check against MDAnalysis: {n_checked} comparisons over 4 cases, "
          + ("all agree" if not problems else f"{len(problems)} DIFFER"))
    return 1 if problems else 0


if __name__ == "__main__":
    sys.exit(main())
