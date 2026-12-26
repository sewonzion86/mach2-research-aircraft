# SSU-1: concept of a Mach 2 research aircraft

[![tests](https://github.com/sewonzion86/mach2-research-aircraft/actions/workflows/tests.yml/badge.svg)](https://github.com/sewonzion86/mach2-research-aircraft/actions/workflows/tests.yml)

How large is a small aircraft without a pilot that cruises at twice the speed of sound, and what engine does it need? SSU-1 is my answer on paper and in CAD: 6 m long, sized around one point, Mach 2 at 20 km.

![CAD model of SSU-1](images/ssu-1.png)

## The design in numbers

| | |
|---|---:|
| Length and span | 6.0 m and 2.45 m |
| Take-off mass | 771 kg, with 207 kg of fuel |
| Drag in cruise | 1.62 kN |
| Lift divided by drag | 3.89 |
| Engine | turbojet, 2.45 kN, 61 kg |
| Air through the engine | 4.5 kg/s |

## Where the drag comes from

![Share of each part of the drag](images/drag_parts.png)

At Mach 2 the largest share comes from the shock waves. How strong they are depends on how smoothly the total cross-section grows and shrinks along the aircraft. That is why the body gets thinner where the wing begins.

![Cross-section along the aircraft, cut at the angle of the Mach waves](images/area_distribution.png)

`wave_drag.py` cuts the CAD model with planes tilted at the angle of the Mach waves and calculates the drag from these areas. It gives 0.038 m², 10% less than the 0.043 m² of my design report. The report also closed the area behind the blunt tail, which counts that part twice, so its value is on the safe side.

## The inlet and the engine

A cone in the inlet slows the air with an oblique shock before the last, straight shock. This keeps 91% of the total pressure. A blunter cone would keep slightly more, up to 93%. The engine is not limited by its compressor but by the heat: the air is already at 390 K when it arrives, and the turbine takes 1400 K.

| Which cone? | Which engine? |
|---|---|
| ![Total pressure kept against the angle of the cone](images/inlet_choice.png) | ![Thrust and specific impulse for three turbine temperatures](images/engine_choice.png) |

![Cutaway of the turbojet](images/engine_cutaway.jpg)

*Five compressor stages, a ring-shaped combustor and one turbine stage. The core is 356 mm wide and fits into a bay of 380 mm.*

![The engine inside the aircraft](images/engine_in_the_aircraft.jpg)

## Run it

```bash
pip install -r requirements.txt
python inlet_cone.py
python turbojet.py
python wave_drag.py
python cruise.py
python -m pytest -q
```

| Path | Content |
|---|---|
| `inlet_cone.py` | Flow over a cone after Taylor and Maccoll, position of the cowl lip, pressure recovery |
| `turbojet.py` | Engine cycle from the inlet to the nozzle, size of the engine for a given thrust |
| `wave_drag.py` | Wave drag straight from the CAD model |
| `cruise.py` | Wing, friction, drag, lift and range at the cruise point |
| `cad/` | Aircraft as one solid and as an assembly, and the engine with its inlet and nozzle, as STEP. The STL opens in 3D on GitHub |
| `make_charts.py`, `test_aircraft.py` | Charts, and checks against the design report, NACA Report 1135 and the exact Sears-Haack body |

These scripts were written again for this repository, from the equations in the design report. They give the same numbers for the inlet, the engine, the drag and the lift. Only the range comes out lower: 1,010 km instead of 1,090 km.

## Limits

- A concept. Nothing has been built or tested.
- The drag comes from theory for slender shapes. There is no CFD of this version of the aircraft.
- Stability is only estimated for pitch. Structure, heating and landing are open.
- The efficiencies in the engine cycle are typical values from textbooks.

---

Sewon Zion S, B.E. Aeronautical Engineering. More projects: [github.com/sewonzion86](https://github.com/sewonzion86)
