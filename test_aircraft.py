import math
import re
from pathlib import Path

import numpy as np
import pytest

from atmosphere import standard_atmosphere
from cruise import cruise, lift_slope, wing
from inlet_cone import cone_flow, lip_position
from turbojet import cycle, size
from wave_drag import STL, area_rule, cut_area, disc, read_stl, slender_body_drag, tube

CAD = Path(__file__).resolve().parent / "cad"


def test_atmosphere_at_20_km():
    air = standard_atmosphere(20000)
    assert air.temperature == pytest.approx(216.65)
    assert air.pressure == pytest.approx(5474.9, rel=1e-4)
    assert air.density == pytest.approx(0.0880, abs=1e-4)
    assert air.speed_of_sound == pytest.approx(295.1, abs=0.1)


def test_cone_against_naca_report_1135():
    assert cone_flow(2.0, 20.0).shock_angle == pytest.approx(37.8, abs=0.05)


def test_inlet_of_the_aircraft():
    c = cone_flow(2.0, 22.0)
    assert c.shock_angle == pytest.approx(39.60, abs=0.01)
    assert c.surface_mach == pytest.approx(1.509, abs=0.001)
    assert c.recovery == pytest.approx(0.912, abs=0.001)
    assert lip_position(0.160, c.shock_angle) == pytest.approx(0.1934, abs=0.0001)


@pytest.mark.parametrize("station, temperature, pressure", [("0 free stream", 390, 42.8), ("2 compressor face", 390, 39.6), ("3 compressor exit", 700, 237.8), ("4 turbine entry", 1400, 225.9), ("5 turbine exit", 1131, 83.7)])
def test_engine_stations(station, temperature, pressure):
    T, p = cycle(2.0, 20000, 6.0, 1400.0).stations[station]
    assert T == pytest.approx(temperature, abs=0.6)
    assert p / 1000 == pytest.approx(pressure, abs=0.15)


def test_engine_performance():
    c = cycle(2.0, 20000, 6.0, 1400.0)
    assert c.fuel_air == pytest.approx(0.0226, abs=5e-5)
    assert c.specific_thrust == pytest.approx(546, abs=1)
    assert c.isp == pytest.approx(2466, abs=3)
    assert c.exit_mach == pytest.approx(2.42, abs=0.01)
    flow, fuel, area = size(c, 2446, 2.0, 20000)
    assert (flow, fuel, area) == pytest.approx((4.48, 0.101, 0.0862), rel=0.005)


def test_wing_and_lift():
    assert wing() == pytest.approx((2.453, 2.621, 0.315, 1.770), abs=0.001)
    assert lift_slope(2.0) == pytest.approx(2.213, abs=0.001)


def test_cruise_point():
    p = cruise()
    assert p.lift_coefficient == pytest.approx(0.1140, abs=0.0002)
    assert p.angle_of_attack == pytest.approx(2.95, abs=0.01)
    assert p.total_drag_coefficient == pytest.approx(0.0293, abs=0.0001)
    assert p.drag == pytest.approx(1617, abs=3)
    assert p.lift_to_drag == pytest.approx(3.89, abs=0.01)
    assert p.best_lift_to_drag == pytest.approx(4.86, abs=0.01)


def test_slender_body_drag_against_sears_and_haack():
    x = np.linspace(0, 4, 62)
    area = 0.1 * (4 * (x / 4) * (1 - x / 4)) ** 1.5
    assert slender_body_drag(x, area) == pytest.approx(4.5 * math.pi * (0.1 / 4) ** 2, rel=1e-4)


def test_cut_through_a_cylinder():
    t = np.concatenate([tube(0, 5, 0.3), disc(0, 0.3, -1), disc(5, 0.3, 1)])
    for tilt in (0.0, 0.5, 1.0):
        n = np.array([math.cos(tilt), math.sin(tilt), 0.0])
        assert cut_area(t, n, 2.5 * n[0]) * n[0] == pytest.approx(math.pi * 0.09, rel=2e-4)


def test_wave_drag_from_the_cad_file():
    drag, _, area = area_rule(read_stl(STL), 2.0, angles=7)
    assert area[-1] == pytest.approx(math.pi * (0.198 ** 2 - 0.160 ** 2), abs=2e-4)
    assert drag == pytest.approx(0.0385, abs=0.002)
    assert drag < 0.0428


@pytest.mark.parametrize("name", ["ssu-1", "ssu-1-assembly"])
def test_cad_opens_at_true_size(name):
    text = (CAD / f"{name}.step").read_text()
    assert "SI_UNIT($,.METRE.)" in text and "SI_UNIT(.MILLI.,.METRE.)" not in text
    number = r"\s*([-+0-9.E]+)\s*"
    points = np.array(re.findall(rf"CARTESIAN_POINT\s*\('',\s*\({number},{number},{number}\)", text), float)
    assert points[:, 0].max() == pytest.approx(6.0, abs=0.01)
