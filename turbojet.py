import math
from collections import namedtuple

from atmosphere import G0, standard_atmosphere

COLD_GAMMA, COLD_CP = 1.40, 1004.5
HOT_GAMMA, HOT_CP = 1.33, 1156.0
HEATING_VALUE = 43e6
COMPRESSOR, TURBINE, SHAFT, BURNER, BURNER_PRESSURE, NOZZLE = 0.84, 0.88, 0.98, 0.98, 0.95, 0.98
Cycle = namedtuple("Cycle", "stations fuel_air specific_thrust isp compressor_work nozzle_pressure_ratio exit_speed exit_mach")


def inlet_recovery(mach):
    return 1.0 if mach <= 1 else 1 - 0.075 * (mach - 1) ** 1.35


def cycle(mach, altitude, pressure_ratio, turbine_temperature):
    air = standard_atmosphere(altitude)
    speed = mach * air.speed_of_sound
    ram = 1 + 0.2 * mach ** 2
    Tt2, pt0 = air.temperature * ram, air.pressure * ram ** 3.5
    pt2 = inlet_recovery(mach) * pt0
    Tt3 = Tt2 * (1 + (pressure_ratio ** ((COLD_GAMMA - 1) / COLD_GAMMA) - 1) / COMPRESSOR)
    pt3 = pressure_ratio * pt2
    Tt4, pt4 = turbine_temperature, BURNER_PRESSURE * pt3
    f = (HOT_CP * Tt4 - COLD_CP * Tt3) / (BURNER * HEATING_VALUE - HOT_CP * Tt4)
    work = COLD_CP * (Tt3 - Tt2)
    Tt5 = Tt4 - work / (SHAFT * (1 + f) * HOT_CP)
    drop = 1 - (1 - Tt5 / Tt4) / TURBINE
    if f <= 0 or drop <= 0:
        return None
    pt5 = pt4 * drop ** (HOT_GAMMA / (HOT_GAMMA - 1))
    if pt5 <= air.pressure:
        return None
    ideal = 1 - (air.pressure / pt5) ** ((HOT_GAMMA - 1) / HOT_GAMMA)
    V9 = NOZZLE * math.sqrt(2 * HOT_CP * Tt5 * ideal)
    thrust = (1 + f) * V9 - speed
    M9 = math.sqrt(2 / (HOT_GAMMA - 1) * ((pt5 / air.pressure) ** ((HOT_GAMMA - 1) / HOT_GAMMA) - 1))
    stations = {"0 free stream": (Tt2, pt0), "2 compressor face": (Tt2, pt2), "3 compressor exit": (Tt3, pt3), "4 turbine entry": (Tt4, pt4), "5 turbine exit": (Tt5, pt5)}
    return Cycle(stations, f, thrust, thrust / (f * G0), work, pt5 / air.pressure, V9, M9)


def size(c, thrust, mach, altitude):
    air = standard_atmosphere(altitude)
    flow = thrust / c.specific_thrust
    return flow, flow * c.fuel_air, flow / (air.density * mach * air.speed_of_sound)


if __name__ == "__main__":
    c = cycle(2.0, 20000, 6.0, 1400.0)
    print("station              temperature   total pressure")
    for name, (T, p) in c.stations.items():
        print(f"{name:20s} {T:8.0f} K {p / 1000:12.1f} kPa")
    flow, fuel, area = size(c, 2446, 2.0, 20000)
    print(f"fuel-air ratio {c.fuel_air:.4f}, specific thrust {c.specific_thrust:.0f} m/s, specific impulse {c.isp:.0f} s")
    print(f"for 2446 N: {flow:.2f} kg/s of air, {fuel:.3f} kg/s of fuel, capture area {area:.4f} m2")
