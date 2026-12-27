"""Free-running room temperature of one flat (no cooling), many cases at once.

One thermal zone with a combined air/radiant node, an outside wall, a ceiling (roof for the top
floor, adiabatic slab for a middle floor) and an adiabatic floor slab, each solved by implicit
finite differences. All parameters may be scalars or arrays of length n_cases.
"""
import numpy as np

SIGMA = 5.67e-8
CONCRETE = (1.6, 2300 * 880.0)   # conductivity W/mK, volumetric heat capacity J/m3K
INSULATION = (0.04, 30 * 1400.0)

BASE = dict(
    floor=50.0, height=2.5,       # m2, m
    facade=20.0,                  # outside wall area including window, m2
    window=6.0,                   # window area, m2
    u_window=3.0, g=0.6,          # W/m2K, solar transmittance
    shade=0.6,                    # factor on solar gain through the window (curtain or blind)
    ins_wall=0.03, ins_roof=0.05, # insulation thickness, m (inside of 150 mm concrete)
    concrete=0.15,
    absorb_wall=0.6, absorb_roof=0.7,
    gain=4.0,                     # internal heat, W per m2 floor
    ach_closed=0.5,               # air changes per hour, windows closed
    open_area=1.0,                # opened window area, m2
    top=0.0,                      # 1 = top floor, 0 = middle floor
    furniture=12000.0,            # J/m2K floor, light fittings and furniture
    t_open=22.0,                  # windows are opened only above this room temperature, deg C
)


def single_sided_flow(area, height, wind, dt):
    """De Gids and Phaff (1982) single-sided flow, m3/s; wind in m/s at the weather station."""
    return 0.5 * area * np.sqrt(0.001 * wind**2 + 0.0035 * height * np.abs(dt) + 0.01)


def layers(conc, ins, n):
    """Conductances and capacities from outside to inside: 4 concrete cells, 2 insulation cells."""
    dc, di = conc / 4, np.maximum(ins, 1e-4) / 2
    r = [dc / 2 / CONCRETE[0]] + [dc / CONCRETE[0]] * 3
    r += [dc / 2 / CONCRETE[0] + di / 2 / INSULATION[0], di / INSULATION[0], di / 2 / INSULATION[0]]
    c = [dc * CONCRETE[1]] * 4 + [di * INSULATION[1]] * 2
    f = lambda v: np.broadcast_to(np.asarray(v, float), (n,))
    return np.array([f(x) for x in r]), np.array([f(x) for x in c])


def simulate(ta, tsky, wind, sun_wall, sun_roof, allowed, cases, step=600, t0=None):
    """ta, tsky, wind, sun_roof: [steps]; sun_wall: [steps, n]; allowed: [steps, n] windows may be open.

    Returns room temperature [steps, n] and ventilation heat removed [steps, n] in W.
    """
    n = sun_wall.shape[1]
    p = {k: np.broadcast_to(np.asarray(cases.get(k, v), float), (n,)) for k, v in BASE.items()}
    HI, HO = 8.0, 20.0
    rw, cw = layers(p["concrete"], p["ins_wall"], n)
    rr, cr = layers(p["concrete"], p["ins_roof"], n)
    aw, af = p["facade"] - p["window"], p["floor"]
    m = 6
    N = 1 + m + m + 2                       # room, wall, ceiling, floor slab (2 cells of 50 mm)
    A = np.zeros((n, N, N)); C = np.zeros((n, N))
    C[:, 0] = p["floor"] * p["height"] * 1.2 * 1005 + p["furniture"] * p["floor"]

    def link(i, j, g):
        A[:, i, i] += g; A[:, j, j] += g; A[:, i, j] -= g; A[:, j, i] -= g

    ext = []
    for start, r, c, area, on in ((1, rw, cw, aw, np.ones(n)), (1 + m, rr, cr, af, p["top"])):
        for k in range(m):
            C[:, start + k] = c[k] * area
        for k in range(m - 1):
            link(start + k, start + k + 1, area / r[k + 1])
        link(start + m - 1, 0, area / (r[m] + 1 / HI))
        ge = on * area / (r[0] + 1 / HO)    # outside surface: air film and half a cell
        A[:, start, start] += ge
        ext.append(ge)
    s = 1 + 2 * m
    C[:, s:s + 2] = (0.05 * CONCRETE[1] * af)[:, None]
    link(0, s, af / (1 / HI + 0.025 / CONCRETE[0]))
    link(s, s + 1, af / (0.05 / CONCRETE[0]))
    g_win = p["window"] * p["u_window"]
    A[:, 0, 0] += g_win
    vol = p["floor"] * p["height"]
    T = np.full((n, N), float(np.mean(ta[: 86400 // step]) if t0 is None else t0))
    out = np.empty((len(ta), n), np.float32); qv = np.empty_like(out)
    idx = np.arange(N)
    for t in range(len(ta)):
        dt = T[:, 0] - ta[t]
        opened = allowed[t] & (dt > 0) & (T[:, 0] > p["t_open"])
        flow = p["ach_closed"] * vol / 3600 + opened * single_sided_flow(p["open_area"], 1.2, wind[t], dt)
        gv = flow * 1.2 * 1005
        M = A.copy(); M[:, 0, 0] += gv
        M[:, idx, idx] += C / step
        lw = 0.9 * 4 * SIGMA * (ta[t] + 273.15) ** 3 * (ta[t] - tsky[t])
        sol = sun_wall[t] * p["window"] * p["g"] * p["shade"]
        b = C / step * T
        b[:, 0] += gv * ta[t] + g_win * ta[t] + p["gain"] * af + 0.3 * sol
        b[:, s] += 0.7 * sol
        b[:, 1] += ext[0] * (ta[t] + (p["absorb_wall"] * sun_wall[t] - 0.3 * lw) / HO)
        b[:, 1 + m] += ext[1] * (ta[t] + (p["absorb_roof"] * sun_roof[t] - lw) / HO)
        T = np.linalg.solve(M, b[..., None])[..., 0]
        out[t] = T[:, 0]; qv[t] = gv * (T[:, 0] - ta[t])
    return out, qv
