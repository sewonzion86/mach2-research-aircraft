import math
from collections import namedtuple

R, GAMMA, G0 = 287.05, 1.4, 9.80665
Air = namedtuple("Air", "temperature pressure density speed_of_sound viscosity")


def standard_atmosphere(h):
    if h <= 11000:
        T = 288.15 - 0.0065 * h
        p = 101325 * (T / 288.15) ** 5.25588
    elif h <= 20000:
        T = 216.65
        p = 22632.06 * math.exp(-G0 * (h - 11000) / (R * T))
    else:
        T = 216.65 + 0.001 * (h - 20000)
        p = 5474.889 * (216.65 / T) ** 34.1632
    return Air(T, p, p / (R * T), math.sqrt(GAMMA * R * T), 1.458e-6 * T ** 1.5 / (T + 110.4))
