#!/usr/bin/env python3
"""
Build modernized MIFit dictionaries (dict.noh.pdb, dict.polarh.pdb, dict.allh.pdb)
from bundled CCP4 monomer CIFs (data/monomers/) and Richardson Lab Top8000
rotamer central values (Hintze et al., 2016, Proteins 84:1177-1189; CC-BY 4.0).
"""

import argparse
import csv
import math
import os
from collections import defaultdict, deque

import gemmi

STANDARD_AAS = [
    "ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE",
    "LEU", "LYS", "MET", "MSE", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL",
]

CHI_DEFS = {
    "ARG": [("N","CA","CB","CG"), ("CA","CB","CG","CD"), ("CB","CG","CD","NE"), ("CG","CD","NE","CZ")],
    "ASN": [("N","CA","CB","CG"), ("CA","CB","CG","OD1")],
    "ASP": [("N","CA","CB","CG"), ("CA","CB","CG","OD1")],
    "CYS": [("N","CA","CB","SG")],
    "GLN": [("N","CA","CB","CG"), ("CA","CB","CG","CD"), ("CB","CG","CD","OE1")],
    "GLU": [("N","CA","CB","CG"), ("CA","CB","CG","CD"), ("CB","CG","CD","OE1")],
    "HIS": [("N","CA","CB","CG"), ("CA","CB","CG","ND1")],
    "ILE": [("N","CA","CB","CG1"), ("CA","CB","CG1","CD1")],
    "LEU": [("N","CA","CB","CG"), ("CA","CB","CG","CD1")],
    "LYS": [("N","CA","CB","CG"), ("CA","CB","CG","CD"), ("CB","CG","CD","CE"), ("CG","CD","CE","NZ")],
    "MET": [("N","CA","CB","CG"), ("CA","CB","CG","SD"), ("CB","CG","SD","CE")],
    "MSE": [("N","CA","CB","CG"), ("CA","CB","CG","SE"), ("CB","CG","SE","CE")],
    "PHE": [("N","CA","CB","CG"), ("CA","CB","CG","CD1")],
    "SER": [("N","CA","CB","OG")],
    "THR": [("N","CA","CB","OG1")],
    "TRP": [("N","CA","CB","CG"), ("CA","CB","CG","CD1")],
    "TYR": [("N","CA","CB","CG"), ("CA","CB","CG","CD1")],
    "VAL": [("N","CA","CB","CG1")],
}


def v_sub(a, b):
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


def v_add(a, b):
    return (a[0] + b[0], a[1] + b[1], a[2] + b[2])


def v_scale(a, s):
    return (a[0] * s, a[1] * s, a[2] * s)


def v_dot(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def v_cross(a, b):
    return (
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    )


def v_norm(a):
    return math.sqrt(v_dot(a, a))


def v_unit(a):
    n = v_norm(a)
    return (a[0] / n, a[1] / n, a[2] / n)


def mat_vec(m, v):
    return (
        m[0][0] * v[0] + m[0][1] * v[1] + m[0][2] * v[2],
        m[1][0] * v[0] + m[1][1] * v[1] + m[1][2] * v[2],
        m[2][0] * v[0] + m[2][1] * v[1] + m[2][2] * v[2],
    )


def dihedral_deg(p1, p2, p3, p4):
    b0 = v_scale(v_sub(p2, p1), -1.0)
    b1 = v_unit(v_sub(p3, p2))
    b2 = v_sub(p4, p3)
    v = v_sub(b0, v_scale(b1, v_dot(b0, b1)))
    w = v_sub(b2, v_scale(b1, v_dot(b2, b1)))
    x = v_dot(v, w)
    y = v_dot(v_cross(b1, v), w)
    return math.degrees(math.atan2(y, x))


def rotate_around_axis(pt, origin, axis_unit, angle_rad):
    v = v_sub(pt, origin)
    c = math.cos(angle_rad)
    s = math.sin(angle_rad)
    term1 = v_scale(v, c)
    term2 = v_scale(v_cross(axis_unit, v), s)
    term3 = v_scale(axis_unit, v_dot(axis_unit, v) * (1.0 - c))
    return v_add(origin, v_add(term1, v_add(term2, term3)))


def align_canonical_frame(coords, has_cb=True):
    """Place CA at origin, N along -X, and CB in +Z half of XZ plane (or C in -Y for GLY)."""
    ca = coords["CA"]
    x_axis = v_unit(v_scale(v_sub(coords["N"], ca), -1.0))

    ref_name = "CB" if has_cb else "C"
    ref = v_sub(coords[ref_name], ca)
    ref_proj = v_sub(ref, v_scale(x_axis, v_dot(ref, x_axis)))
    if has_cb:
        z_axis = v_unit(ref_proj)
        y_axis = v_unit(v_cross(z_axis, x_axis))
    else:
        y_axis = v_unit(v_scale(ref_proj, -1.0))
        z_axis = v_cross(x_axis, y_axis)

    R = (x_axis, y_axis, z_axis)
    return {k: mat_vec(R, v_sub(v, ca)) for k, v in coords.items()}


def load_monomer(monlib_dir, code):
    path = os.path.join(monlib_dir, code[0].lower(), f"{code}.cif")
    doc = gemmi.cif.read(path)
    cc = gemmi.make_chemcomp_from_block(doc[-1])

    adj = defaultdict(set)
    for b in cc.rt.bonds:
        adj[b.id1.atom].add(b.id2.atom)
        adj[b.id2.atom].add(b.id1.atom)

    elems = {a.id: a.el.name for a in cc.atoms}
    coords = {a.id: (a.xyz.x, a.xyz.y, a.xyz.z) for a in cc.atoms}

    drop = {"OXT", "H2", "H3"}
    if code == "PRO":
        drop.add("H")
    for d in drop:
        coords.pop(d, None)
        elems.pop(d, None)
        for nb in list(adj.pop(d, ())):
            adj[nb].discard(d)

    coords = align_canonical_frame(coords, has_cb=("CB" in coords))

    # Place amide H at clean planar peptide geometry (N-H = 0.86 A, CA-N-H = 119 deg)
    if "H" in coords and code != "PRO":
        n_pos = coords["N"]
        ca_pos = coords["CA"]
        c_pos = coords["C"]
        u_nc = v_unit(v_sub(ca_pos, n_pos))
        plane_n = v_unit(v_cross(v_sub(ca_pos, n_pos), v_sub(c_pos, ca_pos)))
        in_plane = v_unit(v_cross(plane_n, u_nc))
        if v_dot(in_plane, v_sub(c_pos, ca_pos)) > 0:
            in_plane = v_scale(in_plane, -1.0)
        ang = math.radians(119.0)
        h_dir = v_add(v_scale(u_nc, math.cos(ang)), v_scale(in_plane, math.sin(ang)))
        coords["H"] = v_add(n_pos, v_scale(h_dir, 0.86))

    atom_order = [a.id for a in cc.atoms if a.id in coords]
    return atom_order, elems, coords, adj


def downstream_atoms(adj, a2, a3):
    visited = {a2, a3}
    q = deque([a3])
    result = []
    while q:
        cur = q.popleft()
        for nb in adj[cur]:
            if nb not in visited:
                visited.add(nb)
                result.append(nb)
                q.append(nb)
    return result


def set_chis(coords, adj, chi_defs, target_chis):
    c = dict(coords)
    for (a1, a2, a3, a4), target in zip(chi_defs, target_chis):
        cur = dihedral_deg(c[a1], c[a2], c[a3], c[a4])
        delta = math.radians(target - cur)
        axis = v_unit(v_sub(c[a3], c[a2]))
        for atom in downstream_atoms(adj, a2, a3):
            c[atom] = rotate_around_axis(c[atom], c[a2], axis, delta)
    return c


def reflect_pro_pucker(coords):
    """Reflect ring atoms across the (N, CA, CB) plane to flip Cg_endo <-> Cg_exo."""
    c = dict(coords)
    p0 = c["CA"]
    n = v_unit(v_cross(v_sub(c["N"], p0), v_sub(c["CB"], p0)))
    for atom in ("CG", "CD", "HB2", "HB3", "HG2", "HG3", "HD2", "HD3"):
        if atom in c:
            d = v_dot(v_sub(c[atom], p0), n)
            c[atom] = v_sub(c[atom], v_scale(n, 2.0 * d))
    # Reflection swaps pro-R / pro-S methylene hydrogens
    for h2, h3 in (("HB2", "HB3"), ("HG2", "HG3"), ("HD2", "HD3")):
        if h2 in c and h3 in c:
            c[h2], c[h3] = c[h3], c[h2]
    return c

def load_top8000_csv(csv_dir, code):
    csv_code = "MET" if code == "MSE" else code
    path = os.path.join(csv_dir, f"{csv_code}.csv")
    if not os.path.exists(path):
        return None
    rows = []
    with open(path, newline="") as fh:
        reader = csv.DictReader(fh)
        chi_cols = [c for c in reader.fieldnames if c.startswith("chi") and c.endswith("_mean")]
        chi_cols.sort(key=lambda s: int(s[3:-5]))
        for r in reader:
            freq = float(r["frequency%"])
            chis = [float(r[c]) for c in chi_cols]
            rows.append((freq, r["rotamer"], chis))
    rows.sort(key=lambda x: x[0], reverse=True)
    return rows


def filter_atoms(atom_order, elems, adj, mode):
    if mode == "noh":
        return [a for a in atom_order if elems[a] != "H"]
    if mode == "allh":
        return list(atom_order)
    if mode == "polarh":
        keep = []
        for a in atom_order:
            if elems[a] != "H":
                keep.append(a)
            elif any(elems.get(nb) in ("N", "O", "S") for nb in adj[a]):
                keep.append(a)
        return keep
    raise ValueError(mode)


def format_atom_name(name, elem):
    if len(name) == 4:
        return name
    if len(elem) == 2:
        return f"{name:<4s}"
    return f" {name:<3s}"


def format_pdb_atom(serial, name, resname, resseq, xyz, bfactor, elem):
    aname = format_atom_name(name, elem)
    return (
        f"ATOM  {serial:5d} {aname:4s} {resname:>3s}  {resseq:4d}    "
        f"{xyz[0]:8.3f}{xyz[1]:8.3f}{xyz[2]:8.3f}  1.00{bfactor:6.2f}      auto  {elem:>2s}\n"
    )


def extract_legacy_extras(legacy_pdb, skip_resnames):
    extra_atom_lines = []
    tail_records = []
    with open(legacy_pdb) as fh:
        for line in fh:
            if line.startswith(("ATOM  ", "HETATM")):
                rname = line[17:20].strip()
                if rname not in skip_resnames:
                    extra_atom_lines.append(line)
            elif line.startswith(("TORSION", "PLANE", "SYNONYM")):
                tail_records.append(line)
    return extra_atom_lines, tail_records


def build_dict(monlib_dir, csv_dir, legacy_pdb, out_path, mode):
    replace_set = set(STANDARD_AAS)
    extra_atoms, tail_records = extract_legacy_extras(legacy_pdb, replace_set)

    lines = [
        "REMARK Dictionary of residues in PDB format.\n",
        f"REMARK Hydrogen level: {mode} (PDB v3 / IUPAC atom naming).\n",
        "REMARK Ideal monomer geometry derived from the CCP4 Monomer Library (LGPL-3.0).\n",
        "REMARK Sidechain rotamers from the Richardson Lab Top8000 central values\n",
        "REMARK   (Hintze et al., 2016, Proteins 84:1177-1189; CC-BY 4.0),\n",
        "REMARK   https://github.com/rlabduke/reference_data\n",
        "REMARK B-factor column stores Top8000 rotamer frequency (%).\n",
        "REMARK\n",
    ]

    total_confs = 0
    for code in STANDARD_AAS:
        atom_order, elems, base_coords, adj = load_monomer(monlib_dir, code)
        kept = filter_atoms(atom_order, elems, adj, mode)
        rotamers = load_top8000_csv(csv_dir, code)

        if code in ("ALA", "GLY"):
            conf_list = [(100.0, "default", base_coords)]
        elif code == "PRO":
            exo = reflect_pro_pucker(base_coords)
            endo = base_coords
            conf_list = [(freq, rot_name, exo if "exo" in rot_name else endo) for freq, rot_name, _ in rotamers]
        else:
            chi_defs = CHI_DEFS[code]
            conf_list = [(freq, rot_name, set_chis(base_coords, adj, chi_defs, chis)) for freq, rot_name, chis in rotamers]

        serial = 1
        for conf_idx, (freq, _rot_name, c) in enumerate(conf_list, start=1):
            for aname in kept:
                lines.append(format_pdb_atom(serial, aname, code, conf_idx, c[aname], freq, elems[aname]))
                serial += 1
            total_confs += 1

    lines.append("REMARK Preserved non-standard residues from legacy dict.noh.pdb\n")
    lines.extend(extra_atoms)

    if mode in ("polarh", "allh"):
        for code in STANDARD_AAS:
            if code != "PRO":
                lines.append(f"SYNONYM {code} HN H\n")
                lines.append(f"SYNONYM {code} H0 H\n")

    lines.extend(tail_records)

    with open(out_path, "w") as out:
        out.writelines(lines)
    print(f"Wrote {out_path}: {len(STANDARD_AAS)} standard AAs ({total_confs} conformers) + legacy extras")


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--monlib", default="data/monomers")
    p.add_argument("--top8000", default="/tmp/top8000_rotamers/Top8000/Top8000_rotamer_central_values")
    p.add_argument("--legacy", default="data/dict.noh.pdb")
    p.add_argument("--outdir", default="data")
    args = p.parse_args()

    for mode, fname in [("noh", "dict.noh.pdb"), ("polarh", "dict.polarh.pdb"), ("allh", "dict.allh.pdb")]:
        build_dict(args.monlib, args.top8000, args.legacy, os.path.join(args.outdir, fname), mode)


if __name__ == "__main__":
    main()
