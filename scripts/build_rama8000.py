#!/usr/bin/env python3
"""
Generate apps/MIFit/ui/rama.h from the Richardson Lab Top8000 (rama8000)
Ramachandran probability grids (CC BY 4.0).

Source:
  https://github.com/rlabduke/reference_data
  (Top8000/Top8000_ramachandran_pct_contour_grids/)

Citation:
  Williams et al. (2018) MolProbity: More and better reference data for
  improved all-atom structure validation. Protein Science 27(1):293-315.
  https://doi.org/10.1002/pro.3330
"""

from collections import defaultdict
from pathlib import Path
import sys

# (c_name, filename, favored_cutoff, allowed_cutoff)
CATEGORIES = [
    ("general",  "rama8000-general-noGPIVpreP.data", 0.02, 0.0005),
    ("gly",      "rama8000-gly-sym.data",            0.02, 0.0010),
    ("transpro", "rama8000-transpro.data",           0.02, 0.0010),
    ("cispro",   "rama8000-cispro.data",             0.02, 0.0020),
    ("prepro",   "rama8000-prepro-noGP.data",        0.02, 0.0010),
    ("ileval",   "rama8000-ileval-nopreP.data",      0.02, 0.0010),
]

# Marching squares edge pairs for cases 0..15
# Bit order: 0=BL(x0,y0), 1=BR(x1,y0), 2=TR(x1,y1), 3=TL(x0,y1)
# Edge IDs:  0=bottom, 1=right, 2=top, 3=left
MS_TABLE = {
    0:  [],
    1:  [(3, 0)],
    2:  [(0, 1)],
    3:  [(3, 1)],
    4:  [(1, 2)],
    5:  [(3, 0), (1, 2)],   # saddle (disambiguated below)
    6:  [(0, 2)],
    7:  [(3, 2)],
    8:  [(2, 3)],
    9:  [(2, 0)],
    10: [(0, 1), (2, 3)],   # saddle (disambiguated below)
    11: [(2, 1)],
    12: [(1, 3)],
    13: [(1, 0)],
    14: [(0, 3)],
    15: [],
}


def load_grid(path: Path):
    """Return 180x180 grid[j][i] where i=phi (-179..179), j=psi (-179..179)."""
    grid = [[0.0] * 180 for _ in range(180)]
    with path.open("r", encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split()
            phi = float(parts[0])
            psi = float(parts[1])
            val = float(parts[2])
            i = int((phi + 180.0) / 2.0) % 180
            j = int((psi + 180.0) / 2.0) % 180
            grid[j][i] = val
    return grid


def pad_periodic(grid):
    """
    Build a 182x182 grid spanning [-180, -179, -177, ..., 179, +180]
    by averaging periodic neighbors at +/-180 so contours terminate cleanly
    at the plot boundary without wrapping across the graph.
    """
    coords = [-180.0] + [-179.0 + 2.0 * k for k in range(180)] + [180.0]
    padded = [[0.0] * 182 for _ in range(182)]

    for j in range(180):
        for i in range(180):
            padded[j + 1][i + 1] = grid[j][i]
        edge = 0.5 * (grid[j][0] + grid[j][179])
        padded[j + 1][0] = edge
        padded[j + 1][181] = edge

    for i in range(180):
        edge = 0.5 * (grid[0][i] + grid[179][i])
        padded[0][i + 1] = edge
        padded[181][i + 1] = edge

    corner = 0.25 * (grid[0][0] + grid[0][179] + grid[179][0] + grid[179][179])
    padded[0][0] = padded[0][181] = padded[181][0] = padded[181][181] = corner
    return coords, padded


def interp_edge(edge, x0, x1, y0, y1, v00, v10, v11, v01, level):
    def t(va, vb):
        denom = vb - va
        if abs(denom) < 1e-15:
            return 0.5
        return max(0.0, min(1.0, (level - va) / denom))

    if edge == 0:
        return (x0 + t(v00, v10) * (x1 - x0), y0)
    if edge == 1:
        return (x1, y0 + t(v10, v11) * (y1 - y0))
    if edge == 2:
        return (x0 + t(v01, v11) * (x1 - x0), y1)
    return (x0, y0 + t(v00, v01) * (y1 - y0))


def extract_contours(grid, level):
    """Extract connected contour polylines [(x, y), ...] at `level`."""
    coords, g = pad_periodic(grid)
    segments = []

    for j in range(181):
        y0, y1 = coords[j], coords[j + 1]
        row0, row1 = g[j], g[j + 1]
        for i in range(181):
            v00, v10 = row0[i], row0[i + 1]
            v01, v11 = row1[i], row1[i + 1]
            idx = (
                (1 if v00 >= level else 0)
                | (2 if v10 >= level else 0)
                | (4 if v11 >= level else 0)
                | (8 if v01 >= level else 0)
            )
            if idx == 0 or idx == 15:
                continue

            if idx == 5:
                center = 0.25 * (v00 + v10 + v11 + v01)
                pairs = [(3, 2), (0, 1)] if center >= level else [(3, 0), (1, 2)]
            elif idx == 10:
                center = 0.25 * (v00 + v10 + v11 + v01)
                pairs = [(3, 0), (1, 2)] if center >= level else [(0, 1), (2, 3)]
            else:
                pairs = MS_TABLE[idx]

            x0, x1 = coords[i], coords[i + 1]
            for e1, e2 in pairs:
                p1 = interp_edge(e1, x0, x1, y0, y1, v00, v10, v11, v01, level)
                p2 = interp_edge(e2, x0, x1, y0, y1, v00, v10, v11, v01, level)
                if abs(p1[0] - p2[0]) > 1e-6 or abs(p1[1] - p2[1]) > 1e-6:
                    segments.append((p1, p2))

    # Chain segments into polylines
    def key(pt):
        return (round(pt[0], 4), round(pt[1], 4))

    adj = defaultdict(list)
    for seg_id, (p1, p2) in enumerate(segments):
        k1, k2 = key(p1), key(p2)
        if k1 == k2:
            continue
        adj[k1].append((seg_id, p1, p2, k2))
        adj[k2].append((seg_id, p2, p1, k1))

    used = [False] * len(segments)
    polylines = []

    def walk(start_key):
        poly = None
        curr = start_key
        while True:
            nxt = None
            for seg_id, pa, pb, kb in adj[curr]:
                if not used[seg_id]:
                    used[seg_id] = True
                    if poly is None:
                        poly = [pa, pb]
                    else:
                        poly.append(pb)
                    nxt = kb
                    break
            if nxt is None:
                break
            curr = nxt
        return poly

    # 1. Open chains first (degree == 1)
    for k, edges in adj.items():
        if len(edges) == 1:
            poly = walk(k)
            if poly and len(poly) >= 2:
                polylines.append(poly)

    # 2. Remaining closed loops (or junctions)
    for k in adj:
        while True:
            poly = walk(k)
            if not poly:
                break
            if len(poly) >= 2:
                polylines.append(poly)

    return polylines


def format_float_array(name, values):
    lines = [f"static float {name}[] = {{"]
    for idx in range(0, len(values), 8):
        chunk = ", ".join(f"{v:8.3f}f" for v in values[idx:idx + 8])
        comma = "," if idx + 8 < len(values) else ""
        lines.append(f"    {chunk}{comma}")
    lines.append("};")
    return "\n".join(lines)


def write_rama_header(data_dir: Path, out_path: Path):
    out = []
    out.append("#ifndef RAMA_DATA_H")
    out.append("#define RAMA_DATA_H")
    out.append("")
    out.append("/*")
    out.append(" * Auto-generated by scripts/build_rama8000.py from the Richardson Lab")
    out.append(" * Top8000 (rama8000) Ramachandran probability contour grids (CC BY 4.0).")
    out.append(" * Source: https://github.com/rlabduke/reference_data")
    out.append(" * Citation: Williams et al. (2018) Protein Science 27(1):293-315.")
    out.append(" */")
    out.append("")

    grids = {}
    for cname, fname, fav_cut, allow_cut in CATEGORIES:
        path = data_dir / fname
        if not path.is_file():
            sys.exit(f"Missing input file: {path}")
        grid = load_grid(path)
        grids[cname] = (grid, fav_cut, allow_cut)

        # 180x180 lookup table: row 0 = psi +179, row 179 = psi -179
        out.append(f"static const char *richardson_{cname}_data[180] = {{")
        for j in range(179, -1, -1):
            row_chars = []
            for i in range(180):
                v = grid[j][i]
                if v >= fav_cut:
                    row_chars.append("X")
                elif v >= allow_cut:
                    row_chars.append("x")
                else:
                    row_chars.append(" ")
            comma = "," if j > 0 else ""
            out.append(f'    "{"".join(row_chars)}"{comma}')
        out.append("};")
        out.append("")

    for cname, _, fav_cut, allow_cut in CATEGORIES:
        grid = grids[cname][0]
        for label, cutoff in (("preferred", fav_cut), ("allowed", allow_cut)):
            polys = extract_contours(grid, cutoff)
            print(f"{cname:9s} {label:9s} (cutoff={cutoff:<6g}): {len(polys):3d} contours, "
                  f"{sum(len(p) for p in polys):5d} vertices")
            x_names, y_names, size_exprs = [], [], []
            for idx, poly in enumerate(polys, start=1):
                xn = f"richardson_{cname}_{label}_x{idx}"
                yn = f"richardson_{cname}_{label}_y{idx}"
                out.append(format_float_array(xn, [p[0] for p in poly]))
                out.append(format_float_array(yn, [p[1] for p in poly]))
                x_names.append(xn)
                y_names.append(yn)
                size_exprs.append(f"sizeof({xn})/sizeof(float)")

            out.append(f"static float *richardson_{cname}_{label}_x[] = {{")
            out.append("    " + ", ".join(x_names))
            out.append("};")
            out.append(f"static float *richardson_{cname}_{label}_y[] = {{")
            out.append("    " + ", ".join(y_names))
            out.append("};")
            out.append(f"static unsigned int richardson_{cname}_{label}_sizes[] = {{")
            out.append("    " + ", ".join(size_exprs))
            out.append("};")
            out.append("")

    out.append("""namespace RamaPlotType
{
    const unsigned int General = 0;
    const unsigned int Gly = 1;
    const unsigned int TransPro = 2;
    const unsigned int CisPro = 3;
    const unsigned int PrePro = 4;
    const unsigned int IleVal = 5;
    const unsigned int Count = 6;
}

class RamaDataBase
{
public:
    virtual ~RamaDataBase()
    {
    }
    virtual unsigned int NumLines() const = 0;
    virtual unsigned int NumSegs(unsigned int line) const = 0;
    virtual float X(unsigned int line, unsigned int seg) const = 0;
    virtual float Y(unsigned int line, unsigned int seg) const = 0;

    // return 0: disallowed; 1: allowed; 2: preferred
    virtual unsigned int region(float phi, float psi) = 0;
};

class OrigRamaData : public RamaDataBase
{
public:
    OrigRamaData();
    virtual ~OrigRamaData()
    {
    }

    unsigned int NumLines() const
    {
        return _line_count;
    }

    unsigned int NumSegs(unsigned int line) const
    {
        return _seg_count[line];
    }

    float X(unsigned int line, unsigned int seg) const
    {
        return _x[line][seg];
    }

    float Y(unsigned int line, unsigned int seg) const
    {
        return _y[line][seg];
    }

    // return 0: disallowed; 1: allowed; 2: preferred
    unsigned int region(float phi, float psi);

private:
    unsigned int _line_count;
    unsigned int _seg_count[3];
    float **_x, **_y;
};

class RichardsonRamaData : public RamaDataBase
{
public:
    RichardsonRamaData(unsigned int type = RamaPlotType::General, bool preferred = true);
    virtual ~RichardsonRamaData()
    {
    }

    unsigned int NumLines() const
    {
        return _line_count;
    }

    unsigned int NumSegs(unsigned int line) const
    {
        if (!_seg_count)
        {
            return 0;
        }
        return _seg_count[line];
    }

    float X(unsigned int line, unsigned int seg) const
    {
        return _x[line][seg];
    }

    float Y(unsigned int line, unsigned int seg) const
    {
        return _y[line][seg];
    }

    // return 0: disallowed; 1: allowed; 2: preferred
    unsigned int region(float phi, float psi);

private:
    float **_x, **_y;
    unsigned int _line_count;
    unsigned int *_seg_count;
    unsigned int _type;
};

#endif // RAMA_DATA_H
""")

    out_path.write_text("\n".join(out), encoding="utf-8")
    print(f"Wrote {out_path} ({out_path.stat().st_size:,} bytes)")


if __name__ == "__main__":
    repo = Path(__file__).resolve().parent.parent
    write_rama_header(repo / "data", repo / "apps/MIFit/ui/rama.h")
