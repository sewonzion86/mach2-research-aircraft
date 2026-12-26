import sys
from pathlib import Path

import numpy as np

STL = Path(__file__).resolve().parent / "cad" / "ssu-1.stl"
LIP, LIP_RADIUS, BASE, BASE_RADIUS, END = 0.1934, 0.160, 6.0, 0.198, 8.5


def read_stl(path):
    raw = np.fromfile(path, np.dtype([("n", "<f4", 3), ("v", "<f4", (3, 3)), ("a", "<u2")]), offset=84)
    return raw["v"].astype(float)


def disc(x, radius, side, n=240):
    a = np.linspace(0, 2 * np.pi, n + 1)
    rim = np.c_[np.full(n + 1, x), radius * np.cos(a), radius * np.sin(a)]
    t = np.stack([np.tile([x, 0.0, 0.0], (n, 1)), rim[:-1], rim[1:]], axis=1)
    return t if side > 0 else t[:, ::-1]


def tube(x0, x1, radius, n=240):
    a = np.linspace(0, 2 * np.pi, n + 1)
    p, q = (np.c_[np.full(n + 1, x), radius * np.cos(a), radius * np.sin(a)] for x in (x0, x1))
    return np.concatenate([np.stack([p[:-1], q[1:], q[:-1]], axis=1), np.stack([p[:-1], p[1:], q[1:]], axis=1)])


def outer_skin(t):
    normal = np.cross(t[:, 1] - t[:, 0], t[:, 2] - t[:, 0])
    normal /= np.linalg.norm(normal, axis=1)[:, None]
    centre = t.mean(axis=1)
    r = np.hypot(centre[:, 1], centre[:, 2])
    outward = (normal[:, 1] * centre[:, 1] + normal[:, 2] * centre[:, 2]) / np.maximum(r, 1e-9)
    widest = np.hypot(t[..., 1], t[..., 2]).max(axis=1)
    duct = (widest < 0.1905) & ((outward < -0.02) | (centre[:, 0] > 0.35))
    spike = (r < 0.9995 * LIP_RADIUS) & (centre[:, 0] < 1.6)
    base = (np.abs(normal[:, 0]) > 0.999) & (centre[:, 0] > BASE - 0.001)
    return t[~(duct | spike | base)]


def cut_area(t, n, distance):
    d = t @ n - distance
    above = d > 0
    crossed = np.isin(above.sum(axis=1), (1, 2))
    if not crossed.any():
        return 0.0
    t, d, above = t[crossed], d[crossed], above[crossed]
    normal = np.cross(t[:, 1] - t[:, 0], t[:, 2] - t[:, 0])
    alone = np.where(above.sum(axis=1) == 1, above.argmax(axis=1), (~above).argmax(axis=1))
    i = np.arange(len(t))
    corner = t[i, alone]
    point = lambda k: corner + (t[i, k] - corner) * (d[i, alone] / (d[i, alone] - d[i, k]))[:, None]
    p, q = point((alone + 1) % 3), point((alone + 2) % 3)
    side = np.sign(np.einsum("ij,ij->i", q - p, np.cross(n, normal)))
    return 0.5 * np.sum(side * (np.cross(p, q) @ n))


def slender_body_drag(x, area, modes=240):
    length = x[-1] - x[0]
    phi = np.r_[np.arccos(1 - 2 * (x[1:-1] - x[0]) / length), np.pi]
    n = np.arange(1, modes + 1)
    shape = np.column_stack([phi / 4 - np.sin(2 * phi) / 8] + [(np.sin((k - 1) * phi) / (k - 1) - np.sin((k + 1) * phi) / (k + 1)) / 4 for k in n[1:]])
    a = (shape.T @ np.linalg.solve((shape / n) @ shape.T, area[1:] - area[0])) / n
    return np.pi / 4 * np.sum(n * a ** 2) / length ** 2


def area_rule(triangles, mach, angles=13, cuts=159, stations=62):
    skin = outer_skin(triangles)
    body = np.concatenate([skin, disc(LIP, LIP_RADIUS, -1), tube(BASE, END, BASE_RADIUS), disc(END, BASE_RADIUS, 1)])
    stream = np.concatenate([tube(LIP, END, LIP_RADIUS), disc(LIP, LIP_RADIUS, -1), disc(END, LIP_RADIUS, 1)])
    x = np.linspace(-0.4, 7.5, cuts)
    beta = np.sqrt(mach ** 2 - 1)
    drag, areas = [], []
    for roll in np.linspace(0, np.pi, angles):
        n = np.array([1.0, -beta * np.cos(roll), -beta * np.sin(roll)]) / mach
        area = np.array([(cut_area(body, n, s * n[0]) - cut_area(stream, n, s * n[0])) * n[0] for s in x])
        start = max(np.flatnonzero(np.abs(area) > 1e-7)[0] - 1, 0)
        s = np.linspace(x[start], x[-1], stations)
        drag.append(slender_body_drag(s, np.interp(s, x, area)))
        areas.append(area)
    weight = np.ones(angles)
    weight[[0, -1]] = 0.5
    weight /= weight.sum()
    return weight @ np.array(drag), x, weight @ np.array(areas)


if __name__ == "__main__":
    mach = float(sys.argv[1]) if len(sys.argv) > 1 else 2.0
    drag, x, area = area_rule(read_stl(STL), mach)
    print(f"wave drag at Mach {mach:g}: D/q = {drag:.4f} m2, largest area {area.max():.3f} m2")
