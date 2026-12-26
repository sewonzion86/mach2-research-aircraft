import math
from collections import namedtuple

from scipy.special import ellipe

from atmosphere import G0, standard_atmosphere
from turbojet import cycle

MACH, ALTITUDE = 2.0, 20000
WING_AREA, ASPECT_RATIO, TAPER, SWEEP = 3.6, 1.671, 0.12, 62.0
TAKE_OFF_MASS, CLIMB_FUEL, CRUISE_FUEL = 771.0, 72.0, 114.0
WAVE_DRAG_AREA = 0.0428
PARTS = {"fuselage": (9.60, 5.927, 1.076), "wing": (4.44, 1.753, 1.0), "fin": (0.96, 0.867, 1.0)}
Point = namedtuple("Point", "lift_coefficient angle_of_attack drag parts total_drag_coefficient lift_to_drag best_lift_to_drag range")


def wing():
    span = math.sqrt(ASPECT_RATIO * WING_AREA)
    root = 2 * WING_AREA / (span * (1 + TAPER))
    mean = 2 / 3 * root * (1 + TAPER + TAPER ** 2) / (1 + TAPER)
    return span, root, TAPER * root, mean


def lift_slope(mach):
    edge = math.sqrt(mach ** 2 - 1) / math.tan(math.radians(SWEEP))
    return 2 * math.pi / math.tan(math.radians(SWEEP)) / ellipe(1 - edge ** 2)


def friction(mach, reynolds_number):
    return 0.455 / (math.log10(reynolds_number) ** 2.58 * (1 + 0.144 * mach ** 2) ** 0.65)


def cruise(wave_drag_area=WAVE_DRAG_AREA):
    air = standard_atmosphere(ALTITUDE)
    speed = MACH * air.speed_of_sound
    q = 0.7 * air.pressure * MACH ** 2
    unit = air.density * speed / air.viscosity
    parts = {name: friction(MACH, unit * length) * form * wet / WING_AREA for name, (wet, length, form) in PARTS.items()}
    skin = sum(parts.values())
    base = math.pi * (0.198 ** 2 - 0.183 ** 2) / MACH ** 2 / WING_AREA
    zero = {"wave": wave_drag_area / WING_AREA, "friction": skin, "small items": 0.1 * skin, "base": base}
    start = TAKE_OFF_MASS - CLIMB_FUEL
    lift = (start - CRUISE_FUEL / 2) * G0 / (q * WING_AREA)
    alpha = lift / lift_slope(MACH)
    zero["lift"] = lift * math.tan(alpha)
    total = sum(zero.values())
    best = 0.5 * math.sqrt(lift_slope(MACH) / (total - zero["lift"]))
    isp = cycle(MACH, ALTITUDE, 6.0, 1400.0).isp
    distance = speed * lift / total * isp * math.log(start / (start - CRUISE_FUEL))
    return Point(lift, math.degrees(alpha), q * WING_AREA * total, zero, total, lift / total, best, distance)


if __name__ == "__main__":
    span, root, tip, mean = wing()
    print(f"wing: span {span:.3f} m, chords {root:.3f} m and {tip:.3f} m, mean chord {mean:.3f} m")
    p = cruise()
    for name, value in p.parts.items():
        print(f"  {name:12s} {value:.4f}")
    print(f"drag coefficient {p.total_drag_coefficient:.4f}, lift coefficient {p.lift_coefficient:.4f} at {p.angle_of_attack:.2f} deg")
    print(f"drag {p.drag:.0f} N, lift-to-drag ratio {p.lift_to_drag:.2f}, at best {p.best_lift_to_drag:.2f}")
    print(f"range in cruise {p.range / 1000:.0f} km")
