import math
from collections import namedtuple

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

G = 1.4
Cone = namedtuple("Cone", "shock_angle surface_mach shock_recovery normal_shock_recovery recovery")


def total_pressure_ratio(normal_mach):
    m = normal_mach ** 2
    return ((G + 1) * m / ((G - 1) * m + 2)) ** (G / (G - 1)) * ((G + 1) / (2 * G * m - (G - 1))) ** (1 / (G - 1))


def flow_behind_shock(mach, shock):
    m = (mach * math.sin(shock)) ** 2
    turn = math.atan(2 / math.tan(shock) * (m - 1) / (mach ** 2 * (G + math.cos(2 * shock)) + 2))
    behind = math.sqrt((1 + (G - 1) / 2 * m) / (G * m - (G - 1) / 2)) / math.sin(shock - turn)
    speed = 1 / math.sqrt(2 / ((G - 1) * behind ** 2) + 1)
    return speed * math.cos(shock - turn), -speed * math.sin(shock - turn)


def taylor_maccoll(angle, v):
    vr, vt = v
    a = (G - 1) / 2 * (1 - vr ** 2 - vt ** 2)
    return [vt, (vt ** 2 * vr - a * (2 * vr + vt / math.tan(angle))) / (a - vt ** 2)]


def surface(mach, shock):
    wall = lambda angle, v: v[1]
    wall.terminal = True
    s = solve_ivp(taylor_maccoll, (shock, 1e-4), flow_behind_shock(mach, shock), events=wall, rtol=1e-9, atol=1e-11)
    speed = abs(s.y_events[0][0][0])
    return s.t_events[0][0], math.sqrt(2 / ((G - 1) * (1 / speed ** 2 - 1)))


def cone_flow(mach, half_angle):
    target = math.radians(half_angle)
    lowest = math.asin(1 / mach)
    angles = np.linspace(lowest + 1e-3, math.radians(70), 60)
    previous = angles[0]
    for shock in angles[1:]:
        if surface(mach, shock)[0] > target:
            break
        previous = shock
    else:
        raise ValueError("the shock detaches from this cone")
    shock = brentq(lambda b: surface(mach, b)[0] - target, previous, shock, xtol=1e-10)
    _, m = surface(mach, shock)
    first = total_pressure_ratio(mach * math.sin(shock))
    second = total_pressure_ratio(m) if m > 1 else 1.0
    return Cone(math.degrees(shock), m, first, second, first * second)


def lip_position(lip_radius, shock_angle):
    return lip_radius / math.tan(math.radians(shock_angle))


if __name__ == "__main__":
    c = cone_flow(2.0, 22.0)
    print(f"shock angle            {c.shock_angle:.2f} deg")
    print(f"Mach number at surface {c.surface_mach:.3f}")
    print(f"total pressure kept    {c.recovery:.3f}")
    print(f"cowl lip at            {1000 * lip_position(0.160, c.shock_angle):.1f} mm behind the tip")
