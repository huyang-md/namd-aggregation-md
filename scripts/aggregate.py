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

"""Generic self-assembly observables — works for any solute, not just chromophores.

Answers the questions every self-assembly study asks, whatever the chemistry:
how big are the aggregates, what shape are they, what are they made of, and how
are they organised inside?

    python aggregate.py --dir <case> --traj 04_prod.dcd --last-ns 50
    python aggregate.py --dir <case> --traj 04_prod.dcd 04_prod_02.dcd --last-ns 50
    python aggregate.py --dir <case> --traj nowater.dcd --frame-ps 100 --mode contact

Several trajectory files of the same system are merged into one timeline:
segments are ordered by their first step, frames repeating an already-covered
step are dropped, and gaps in the coverage are reported.

Complements analyze.py: that one handles stacking geometry (planes, slip, J/H);
this one handles aggregation statistics and structure, which apply to micelles,
vesicles, fibrils, co-assemblies and inorganic clusters alike.

Outputs (CSV, Origin/Grace friendly):
    clusters.csv              size distribution over the sampled frames
    clusters_timeseries.csv   per-frame cluster count, largest size, mean size
    shape.csv                 per-frame size, Rg and shape descriptors of the largest cluster
    composition.csv           molecule-type make-up of each cluster (multi-component only)
    density_profile.csv       radial density of solute around the largest cluster's centre
    summary.txt               human summary; the same text is kept as aggregate_summary.txt,
                              because analyze.py writes its own summary.txt into the same
                              directory when both tools run on one system
Optional extras:
    clusters_vmd.tcl          --vmd-out: VMD script colouring molecules by cluster
    *.png                     --plots: distribution / timeseries / Rg / density (matplotlib)
"""
from __future__ import annotations

import argparse
import csv
import os
import sys
from collections import Counter, defaultdict, deque

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import namdlib  # noqa: E402
import scaffold  # noqa: E402

WATER = {"TIP3", "TIP2", "WAT", "HOH", "SOL", "TIPS", "SPC", "TIP4"}
IONS = {"SOD", "CLA", "POT", "CAL", "MG", "ZN", "NA", "CL", "K", "CA", "CES", "BRO", "IOD"}
# a box whose angles leave 90 deg by more than this is reported: every periodic
# operation here assumes a rectangular box
BOX_TILT_TOL = 0.5


# --------------------------------------------------------------------------- #
# molecule bookkeeping
# --------------------------------------------------------------------------- #
def solute_molecules(atoms):
    """Group solute atoms into molecules: list of (resname, [atom dicts])."""
    mols = defaultdict(list)
    for a in atoms:
        rn = a["resname"]
        if rn in WATER or rn in IONS:
            continue
        mols[(rn, a["resid"])].append(a)
    ordered = [((rn, rid), mols[(rn, rid)]) for rn, rid in sorted(mols)]
    return ordered


def index_map(dcd, psf_natoms, molecules):
    """Return (indices into the trajectory, atoms-per-molecule list, description)."""
    per = [len(ats) for _key, ats in molecules]
    total = sum(per)
    if dcd.natoms == psf_natoms:
        idx = np.concatenate([np.array([a["serial"] - 1 for a in ats]) for _k, ats in molecules])
        return idx, per, "full system (indices from PSF)"
    if dcd.natoms == total:
        return np.arange(total), per, "solute-only trajectory"
    raise SystemExit(
        f"trajectory has {dcd.natoms:,} atoms; PSF has {psf_natoms:,} and the solute "
        f"totals {total:,}. Neither matches — pass the matching PSF.")


# --------------------------------------------------------------------------- #
# clustering
# --------------------------------------------------------------------------- #
def molecule_reach(coords_by_mol, cents):
    """Bounding radius of each molecule: its farthest atom from its centroid."""
    return np.array([float(np.sqrt(((c - k) ** 2).sum(axis=1)).max())
                     for c, k in zip(coords_by_mol, cents)])


def linking_pairs(coords_by_mol, cell, cutoff, mode):
    """(i, j) pairs, i < j, that belong to one cluster under the criterion.

    In contact mode two molecules are compared atom by atom only when their
    centroids are no further apart than the cutoff plus both bounding radii.
    That is an exact bound -- two atoms cannot be within the cutoff if the
    centroids are further -- so the tip-to-tip contact of two long molecules is
    never lost. A fixed margin does lose those: on real trajectories 6-11 % of
    the touching pairs had their centroids more than 12 A apart.
    """
    cents = np.array([c.mean(axis=0) for c in coords_by_mol])
    delta = cents[:, None, :] - cents[None, :, :]
    delta = namdlib.minimum_image(delta, cell)
    cdist = np.linalg.norm(delta, axis=2)
    if mode == "centroid":
        rows, cols = np.where(np.triu(cdist <= cutoff, k=1))
        return [(int(i), int(j)) for i, j in zip(rows, cols)]
    reach = molecule_reach(coords_by_mol, cents)
    rows, cols = np.where(np.triu(cdist <= cutoff + reach[:, None] + reach[None, :], k=1))
    links = []
    for i, j in zip(rows, cols):
        d = coords_by_mol[i][:, None, :] - coords_by_mol[j][None, :, :]
        d = namdlib.minimum_image(d, cell)
        if float(np.sqrt((d ** 2).sum(axis=2)).min()) <= cutoff:
            links.append((int(i), int(j)))
    return links


def labels_from_links(n, links):
    """Union-find over the linking pairs; returns a label array (one per molecule)."""
    parent = list(range(n))

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    for i, j in links:
        ri, rj = find(i), find(j)
        if ri != rj:
            parent[rj] = ri
    return np.array([find(i) for i in range(n)])


def cluster_labels(coords_by_mol, cell, cutoff, mode):
    """Label array, one per molecule; molecules of one cluster share a label."""
    return labels_from_links(len(coords_by_mol),
                             linking_pairs(coords_by_mol, cell, cutoff, mode))


def cluster_sizes_and_percolation(coords_by_mol, cell, cutoff, mode):
    """(cluster sizes, largest first; whether the largest cluster percolates).

    analyze.py reports cluster sizes with the same criterion as this tool; the
    flag lets it warn about a "cluster" that is a network joined to its own
    periodic image, whose size is not an aggregate size.
    """
    links = linking_pairs(coords_by_mol, cell, cutoff, mode)
    groups = group_by_label(labels_from_links(len(coords_by_mol), links))
    _pts, percolating = gather_cluster(coords_by_mol, groups[0], cell, links)
    return [len(g) for g in groups], bool(percolating)


def group_by_label(labels):
    groups = defaultdict(list)
    for i, lab in enumerate(labels):
        groups[lab].append(i)
    return sorted(groups.values(), key=len, reverse=True)


# --------------------------------------------------------------------------- #
# shape
# --------------------------------------------------------------------------- #
def gather_cluster(mol_xyz, members, cell, links=()):
    """Atoms of one cluster in a mutually consistent frame, and whether it percolates.

    Each molecule is already whole internally, but two molecules in the same
    cluster can still sit on opposite sides of the periodic boundary. Given the
    cluster's contacts, molecules are placed by walking the contact graph
    outwards from the first member, each at the image whose displacement from
    the molecule it was reached through is the minimum-image vector of that
    contact. Placing every molecule relative to the first member instead folds
    the far side of any cluster larger than half the box onto the wrong image,
    and its radius of gyration and shape come out wrong.

    Without `links` every member is placed relative to the first member, which
    is right only for a cluster smaller than half the box.

    Returns (points, percolating). A cluster percolates when one of its contacts
    joins two molecules that are not mutual minimum images in this arrangement:
    the contact graph then has a cycle winding around the box, the cluster is
    joined to its own periodic image, and it is a network rather than a
    discrete object.
    """
    members = list(members)
    cents = [m.mean(axis=0) for m in mol_xyz]

    def mic(v):
        return namdlib.minimum_image(v, cell)

    inside = set(members)
    adj = defaultdict(list)
    for i, j in links:
        adj[i].append(j)
        adj[j].append(i)
    root = members[0]
    placed = {root: mol_xyz[root]}
    queue = deque([root])
    while queue:
        k = queue.popleft()
        ck = placed[k].mean(axis=0)
        for nb in adj[k]:
            if nb in placed or nb not in inside:
                continue
            placed[nb] = mol_xyz[nb] + (ck + mic(cents[nb] - cents[k]) - cents[nb])
            queue.append(nb)
    percolating = any(
        np.linalg.norm(placed[j].mean(axis=0) - placed[i].mean(axis=0)
                       - mic(cents[j] - cents[i])) > 1e-6
        for i, j in links if i in placed and j in placed)
    ref = cents[root]
    out = [placed.get(m, mol_xyz[m] + (ref + mic(cents[m] - ref) - cents[m])) for m in members]
    return np.concatenate(out), bool(percolating)


def gyration(atoms_xyz):
    """Return (Rg, asphericity, acylindricity, relative anisotropy, shape class)."""
    c = atoms_xyz.mean(axis=0)
    r = atoms_xyz - c
    # gyration tensor (mass-weighted would need masses; atom count is a fine proxy)
    g = (r.T @ r) / len(atoms_xyz)
    ev = np.sort(np.linalg.eigvalsh(g))          # ascending
    ev = np.clip(ev, 0.0, None)
    rg = float(np.sqrt(ev.sum()))
    if rg <= 0:
        return 0.0, 0.0, 0.0, 0.0, "single"
    l1, l2, l3 = ev
    asphericity = float(l3 - 0.5 * (l1 + l2)) / (rg ** 2)
    acylindricity = float(l2 - l1) / (rg ** 2)
    trace2 = float(l1 + l2 + l3) ** 2
    kappa2 = 1.0 - 3.0 * float(l1 * l2 + l2 * l3 + l3 * l1) / max(trace2, 1e-12)
    # crude classification from the eigenvalue ratios
    ratios = ev / max(l3, 1e-12)
    if kappa2 < 0.05:
        shape = "sphere"
    elif ratios[0] < 0.15 and ratios[1] < 0.35:
        shape = "rod"
    elif ratios[0] < 0.15:
        shape = "slab"
    else:
        shape = "irregular"
    return rg, asphericity, acylindricity, float(kappa2), shape


# --------------------------------------------------------------------------- #
# optional VMD visualisation
# --------------------------------------------------------------------------- #
VMD_COLORS = [1, 3, 4, 7, 10, 11, 12, 13, 14, 9, 17, 5]
# red orange yellow green cyan purple lime mauve ochre pink chartreuse tan


def _mol_selection(molecules, members):
    """VMD atomselection string covering the given molecule indices."""
    by_res = defaultdict(list)
    for m in members:
        (rn, rid), _ats = molecules[m]
        by_res[rn].append(rid)
    return " or ".join(
        f"resname {rn} and resid " + " ".join(str(r) for r in sorted(rids))
        for rn, rids in sorted(by_res.items()))


def write_vmd_script(path, frame, t_ns, molecules, labels, has_solvent):
    """Write a Tcl script that colours molecules by cluster membership of one frame.

    Load the PSF + trajectory in VMD first, then File -> Source File... this
    script (or `source <file>` in the Tk console). Every cluster with two or
    more molecules gets its own colour; singletons share grey; water and ions
    are drawn as small dim points. Returns the number of coloured clusters.
    """
    groups = group_by_label(labels)
    when = f"frame {frame} ({t_ns:.1f} ns)" if t_ns is not None else f"frame {frame}"
    lines = [
        "# generated by aggregate.py -- colour molecules by cluster",
        f"# {when} of the loaded trajectory",
        "# usage: load the PSF and trajectory in VMD, then File -> Source File... this file",
        "set molid [molinfo top]",
        "while {[molinfo $molid get numreps] > 0} { mol delrep 0 $molid }",
        "",
    ]
    if has_solvent:
        lines += [
            "# water and ions, dim",
            "mol representation Points 2.0",
            "mol color ColorID 2",
            "mol selection {water or ion}",
            "mol addrep $molid",
            "",
        ]
    n_multi = 0
    for members in [g for g in groups if len(g) >= 2]:
        color = VMD_COLORS[n_multi % len(VMD_COLORS)]
        lines += [
            f"# cluster {n_multi + 1}: {len(members)} molecules",
            "mol representation CPK 1.0 0.3 30.0",
            f"mol color ColorID {color}",
            "mol selection {" + _mol_selection(molecules, members) + "}",
            "mol addrep $molid",
            "",
        ]
        n_multi += 1
    singles = [g[0] for g in groups if len(g) == 1]
    if singles:
        lines += [
            f"# {len(singles)} molecules that are alone (cluster of 1)",
            "mol representation CPK 1.0 0.3 30.0",
            "mol color ColorID 2",
            "mol selection {" + _mol_selection(molecules, singles) + "}",
            "mol addrep $molid",
            "",
        ]
    if n_multi == 0:
        lines += ["# (no cluster of two or more molecules in this frame)", ""]
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join(lines))
    return n_multi


# --------------------------------------------------------------------------- #
# optional PNG plots (matplotlib)
# --------------------------------------------------------------------------- #
def write_plots(outdir, size_counts, total_frames, series, shape_rows,
                density_info, time_label):
    """Render PNG plots of the analysis and return how many were written.

    The caller catches ImportError (matplotlib missing) and continues: the
    CSVs remain the primary output, plots are a convenience.
    """
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    n_written = 0

    def save(fig, name):
        nonlocal n_written
        fig.tight_layout()
        fig.savefig(os.path.join(outdir, name), dpi=150)
        plt.close(fig)
        n_written += 1

    sizes = sorted(size_counts)
    fig, ax = plt.subplots(figsize=(6, 4))
    ax.bar([str(s) for s in sizes], [size_counts[s] / max(1, total_frames) for s in sizes])
    ax.set_xlabel("cluster size (molecules)")
    ax.set_ylabel("fraction of frames")
    ax.set_title("cluster size distribution")
    save(fig, "clusters_distribution.png")

    t = [r[0] for r in series]
    fig, ax = plt.subplots(figsize=(6, 4))
    ax.plot(t, [r[2] for r in series], marker=".", label="largest cluster")
    ax.plot(t, [r[3] for r in series], marker=".", label="mean cluster")
    ax.set_xlabel(time_label)
    ax.set_ylabel("molecules")
    ax.legend()
    ax.set_title("cluster sizes over time")
    save(fig, "clusters_timeseries.png")

    fig, ax = plt.subplots(figsize=(6, 4))
    ax.plot(t, [r[2] for r in shape_rows], marker=".")
    ax.set_xlabel(time_label)
    ax.set_ylabel("Rg (A)")
    ax.set_title("radius of gyration of the largest cluster")
    save(fig, "shape_rg.png")

    if density_info is not None:
        shell_edges, density = density_info
        mid = 0.5 * (shell_edges[:-1] + shell_edges[1:])
        fig, ax = plt.subplots(figsize=(6, 4))
        ax.plot(mid, density)
        ax.set_xlabel("r (A)")
        ax.set_ylabel("solute density (1/A^3)")
        ax.set_title("radial density around the largest cluster")
        save(fig, "density_profile.png")
    return n_written


# --------------------------------------------------------------------------- #
def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--dir", required=True)
    p.add_argument("--traj", required=True, nargs="+", metavar="TRAJ",
                   help="one or more .dcd files inside --dir (segments of one "
                        "system: ordered by step, overlaps trimmed, gaps reported)")
    p.add_argument("--psf")
    p.add_argument("--last-ns", type=float)
    p.add_argument("--frame-ps", type=float, help="frame spacing for VMD exports")
    p.add_argument("--stride", type=int, default=1)
    p.add_argument("--max-frames", type=int, default=0)
    p.add_argument("--outdir", default="analysis")
    p.add_argument("--cutoff", type=float, default=4.0, help="contact / centroid cutoff in A")
    p.add_argument("--mode", choices=("contact", "centroid"), default="contact")
    p.add_argument("--shell", type=float, default=0.5, help="radial density shell width in A")
    p.add_argument("--rmax", type=float, default=30.0, help="radial density max distance in A")
    p.add_argument("--no-density", action="store_true")
    p.add_argument("--keep-mixed", action="store_true",
                   help="analyse every frame even when the selected window mixes frame "
                        "spacings; per-frame averages then lean toward the finely sampled "
                        "part (default: thin the window to its coarsest cadence)")
    p.add_argument("--vmd-out", nargs="?", const="clusters_vmd.tcl",
                   help="also write a VMD Tcl script that colours molecules by cluster "
                        "(optional file name, default clusters_vmd.tcl inside --outdir; "
                        "source it in VMD after loading the PSF + trajectory)")
    p.add_argument("--plots", action="store_true",
                   help="also render PNG plots into --outdir (needs matplotlib; "
                        "skipped with a notice if it is not installed)")
    return p.parse_args(argv)


def main(argv=None):
    a = parse_args(argv)
    d = os.path.abspath(a.dir)
    trajs = [t if os.path.isabs(t) else os.path.join(d, t) for t in a.traj]
    for t in trajs:
        if not os.path.exists(t):
            sys.exit(f"no such trajectory: {t}")

    case = scaffold.load_case(d) if os.path.exists(os.path.join(d, scaffold.CASE_FILE)) else None
    ts_fs = (case or {}).get("timestep_fs", 2.0)
    psf = a.psf or os.path.join(d, (case or {}).get("psf", "ionized.psf"))

    natoms, atoms = namdlib.read_psf(psf)
    molecules = solute_molecules(atoms)
    if not molecules:
        sys.exit("no solute molecules found (everything looks like water/ions)")
    kinds = Counter(rn for (rn, _rid), _ats in molecules)

    mcd = namdlib.MultiDcd(trajs, dt_ps=ts_fs / 1000.0, frame_ps=a.frame_ps)
    idx, per, how = index_map(mcd, natoms, molecules)
    nmol = len(molecules)

    times = mcd.times_ps()
    total_ns = times[-1] / 1000.0 if times and times[-1] is not None else None

    last = a.last_ns if a.last_ns is not None else (case or {}).get("analysis", {}).get("default_last_ns")
    if last and total_ns is not None:
        cutoff = total_ns - float(last)
        sel = [k for k, t in enumerate(times) if t is not None and t / 1000.0 > cutoff]
    else:
        sel = list(range(mcd.nframes))
    sel = sel[:: max(1, a.stride)]
    # a window that mixes cadences (a 10 ps segment, then a 100 ps one) would
    # let every per-frame average lean toward the finely sampled part
    keep, resample = namdlib.even_out_spacing(
        [times[i] for i in sel],
        [os.path.basename(mcd.frames[i][0].path) for i in sel], a.keep_mixed)
    if keep is not None:
        sel = [sel[k] for k in keep]
    if a.max_frames:
        sel = sel[: a.max_frames]
    if not sel:
        sys.exit("no frames selected")

    print(f"trajectory : {', '.join(mcd.segment_names())}")
    print(f"atoms      : {mcd.natoms:,} ({how})")
    print(f"solute     : {nmol} molecules, types {dict(kinds)}")
    seg_desc = mcd.describe()
    if seg_desc:
        print(f"segments   : {seg_desc}")
    if resample:
        print(f"resampled  : {resample}")
    if total_ns is not None:
        span = (f"{times[sel[0]] / 1000.0:.1f} -> {times[sel[-1]] / 1000.0:.1f} ns, "
                f"{namdlib.spacing_label([times[i] for i in sel])}")
    else:
        span = "step info unavailable"
    print(f"frames     : {len(sel):,} of {mcd.nframes:,}  ({span})")

    outdir = a.outdir if os.path.isabs(a.outdir) else os.path.join(d, a.outdir)
    try:
        os.makedirs(outdir, exist_ok=True)
        probe = os.path.join(outdir, ".write_test")
        open(probe, "w").close()
        os.remove(probe)
    except OSError as exc:
        sys.exit(f"cannot write to {outdir}: {exc}")

    multi = len(kinds) > 1
    size_counts = Counter()
    series = []
    shape_rows = []
    comp_rows = []
    shell_edges = np.arange(0.0, a.rmax + a.shell * 0.5, a.shell)
    dens = np.zeros(len(shell_edges) - 1)
    dens_frames = 0
    charge_state = Counter()
    n_percolating = 0
    box_tilt_frames, box_tilt_max = 0, 0.0

    offsets = np.concatenate([[0], np.cumsum(per)])
    vmd_labels = None

    for k, i in enumerate(sel):
        coords, cell = mcd.frame(i, idx)
        if cell is None:
            sys.exit("trajectory has no unit cell; pass a trajectory that carries it")
        tilt = namdlib.box_tilt(cell)
        if tilt > BOX_TILT_TOL:
            box_tilt_frames += 1
            box_tilt_max = max(box_tilt_max, tilt)
        x = np.asarray(coords, dtype=np.float64)
        mol_xyz = [x[offsets[m]:offsets[m + 1]] for m in range(nmol)]
        mol_xyz = [namdlib.unwrap_molecule(c, cell) for c in mol_xyz]

        links = linking_pairs(mol_xyz, cell, a.cutoff, a.mode)
        labels = labels_from_links(nmol, links)
        groups = group_by_label(labels)
        if k == len(sel) - 1:
            vmd_labels = labels
        sizes = [len(g) for g in groups]
        for s in sizes:
            size_counts[s] += 1

        t_val = times[i] / 1000.0 if times[i] is not None else float(i)
        series.append((t_val, len(groups), max(sizes), float(np.mean(sizes))))

        # largest cluster: shape + composition + radial density
        big = groups[0]
        pts, percolating = gather_cluster(mol_xyz, big, cell, links)
        rg, asp, acyl, kappa2, shape = gyration(pts)
        if percolating:
            # a network joined to its own periodic image has no size or shape
            n_percolating += 1
            rg = asp = acyl = kappa2 = float("nan")
            shape = "percolating"
        shape_rows.append((t_val, len(big), rg, asp, acyl, kappa2, shape))

        if multi:
            counts = Counter(molecules[m][0][0] for m in big)
            comp_rows.append((t_val, len(big), dict(counts)))

        if not a.no_density and len(big) >= 2 and not percolating:
            centre = pts.mean(axis=0)
            delta = pts - centre
            delta = namdlib.minimum_image(delta, cell)
            dist = np.linalg.norm(delta, axis=1)
            dens += np.histogram(dist, bins=shell_edges)[0]
            dens_frames += 1

        for m in big:
            charge_state[molecules[m][0][0]] += 1

        if (k + 1) % 200 == 0:
            print(f"  ... {k + 1}/{len(sel)} frames", flush=True)

    mcd.close()

    # ---- outputs ---------------------------------------------------------
    total_frames = len(sel)
    with open(os.path.join(outdir, "clusters.csv"), "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["cluster_size", "n_clusters", "fraction_of_frames"])
        for s in sorted(size_counts):
            w.writerow([s, size_counts[s], f"{size_counts[s] / total_frames:.5f}"])

    with open(os.path.join(outdir, "clusters_timeseries.csv"), "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["time_ns" if total_ns is not None else "frame",
                    "n_clusters", "largest_cluster", "mean_cluster_size"])
        for row in series:
            w.writerow([f"{row[0]:.3f}", row[1], row[2], f"{row[3]:.2f}"])

    with open(os.path.join(outdir, "shape.csv"), "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["time_ns" if total_ns is not None else "frame", "largest_cluster",
                    "Rg_A", "asphericity", "acylindricity", "rel_anisotropy", "shape"])
        for row in shape_rows:
            w.writerow([f"{row[0]:.3f}", row[1], f"{row[2]:.2f}", f"{row[3]:.4f}",
                        f"{row[4]:.4f}", f"{row[5]:.4f}", row[6]])

    if comp_rows:
        all_types = sorted(kinds)
        with open(os.path.join(outdir, "composition.csv"), "w", newline="", encoding="utf-8") as fh:
            w = csv.writer(fh)
            w.writerow(["time_ns" if total_ns is not None else "frame", "largest_cluster"]
                       + [f"n_{t}" for t in all_types])
            for t_val, size, counts in comp_rows:
                w.writerow([f"{t_val:.3f}", size] + [counts.get(t, 0) for t in all_types])

    density_info = None
    if dens_frames:
        mid = 0.5 * (shell_edges[:-1] + shell_edges[1:])
        shell_vol = (4.0 / 3.0) * np.pi * (shell_edges[1:] ** 3 - shell_edges[:-1] ** 3)
        density = dens / (dens_frames * shell_vol)
        density_info = (shell_edges, density)
        with open(os.path.join(outdir, "density_profile.csv"), "w", newline="", encoding="utf-8") as fh:
            w = csv.writer(fh)
            w.writerow(["r_A", "solute_density_per_A3"])
            for r_, rho in zip(mid, density):
                w.writerow([f"{r_:.2f}", f"{rho:.6f}"])

    if a.vmd_out and vmd_labels is not None:
        vmd_path = a.vmd_out if os.path.isabs(a.vmd_out) else os.path.join(outdir, a.vmd_out)
        t_last = times[sel[-1]] / 1000.0 if times[sel[-1]] is not None else None
        n_coloured = write_vmd_script(vmd_path, sel[-1], t_last, molecules,
                                      vmd_labels, natoms > sum(per))
        print(f"vmd script : {vmd_path} ({n_coloured} clusters coloured; "
              "source it in VMD after loading the PSF + trajectory)")
    if a.plots:
        try:
            n_png = write_plots(outdir, size_counts, total_frames, series, shape_rows,
                                density_info, "time (ns)" if total_ns is not None else "frame")
            print(f"plots      : {n_png} PNG files in {outdir}")
        except ImportError:
            print("plots      : skipped -- matplotlib is not installed (pip install matplotlib)")

    # ---- summary ---------------------------------------------------------
    sizes_flat = [r[2] for r in series]        # r[2] is the largest cluster size
    rgs = [r[2] for r in shape_rows]
    sized = [r for r in rgs if r == r]         # frames where the cluster is a discrete object
    shapes = Counter(r[6] for r in shape_rows)
    q = max(1, len(series) // 4)
    first_mean = np.mean([r[3] for r in series[:q]])
    last_mean = np.mean([r[3] for r in series[-q:]])
    trend = ("growing" if last_mean > first_mean * 1.15
             else "shrinking" if last_mean < first_mean * 0.85 else "stable")

    last_label = ("last discrete frame" if n_percolating
                  and shape_rows[-1][6] == "percolating" else "last")
    if sized:
        rg_line = (f"radius of gyration of the largest cluster: mean {np.mean(sized):.2f} A, "
                   f"{last_label} {sized[-1]:.2f} A"
                   + (f"  ({len(sized)} of {total_frames} frames, see PERCOLATION)"
                      if n_percolating else ""))
    else:
        rg_line = ("radius of gyration of the largest cluster: not defined, "
                   "the cluster percolates in every frame")
    lines = [
        f"trajectory : {', '.join(mcd.segment_names())}",
        f"frames     : {total_frames:,} (stride {a.stride})",
        *( [f"resampled  : {resample}"] if resample else [] ),
        f"solute     : {nmol} molecules of {dict(kinds)}",
        f"criterion  : {a.mode}, cutoff {a.cutoff} A",
        "",
        f"largest cluster : mean {np.mean(sizes_flat):.1f}, max {max(sizes_flat)}, "
        f"final {sizes_flat[-1]} of {nmol} molecules",
        f"mean cluster    : {first_mean:.1f} -> {last_mean:.1f} molecules ({trend})",
        rg_line,
        f"shape of the largest cluster: " + ", ".join(f"{k} {v}" for k, v in shapes.most_common()),
    ]
    if n_percolating:
        lines.append(
            f"PERCOLATION: the largest cluster wraps around the periodic box in "
            f"{n_percolating} of {total_frames} frames -- it is a contact network joined "
            "to its own image, not a discrete aggregate, so its Rg, shape and radial "
            "density are not reported there and its size is not an aggregate size. "
            "Try --mode centroid or a smaller --cutoff.")
    if box_tilt_frames:
        lines.append(
            f"BOX WARNING: the box is not rectangular -- its angles leave 90 deg by up to "
            f"{box_tilt_max:.1f} deg in {box_tilt_frames} of {total_frames} frames. Distances "
            "across the periodic boundary are computed as for a rectangular box and are not "
            "exact; a box that shears like this comes from a barostat such as useFlexibleCell.")
    if dens_frames:
        peak = float(mid[int(np.argmax(density))])
        lines.append(f"radial density peaks at {peak:.1f} A from the cluster centre "
                     f"(core-shell structure if this is not ~0)")
    if multi:
        lines.append("composition: see composition.csv (molecule types in the largest cluster)")

    txt = "\n".join(lines)
    # analyze.py writes its own summary.txt into the same directory; the tool-named copy
    # is what survives when both tools run on one system
    for name in ("summary.txt", "aggregate_summary.txt"):
        with open(os.path.join(outdir, name), "w", encoding="utf-8") as fh:
            fh.write(txt + "\n")
    print("\n" + txt)
    print(f"\nwrote {outdir}")
    return 0


if __name__ == "__main__":
    sys.exit(main())