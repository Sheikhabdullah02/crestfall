# Crestfall: a car suspension simulation in MATLAB

A MATLAB model of a rally car driving over a crest, used to find suspension settings that land flatter. It includes the moments when the tyres leave the ground.

![Pitch and rear tyre force at 120 km/h, default and chosen settings](crest.png)

## What it found

At 120 km/h, against the default suspension:

| | Default | Chosen |
|---|---|---|
| Highest pitch | 0.89 rad | **0.18 rad** |
| Hardest rear landing | 48.9 kN | **41.2 kN** |
| Front wheels in the air | **0.74 s** | 0.91 s |
| Rear wheels in the air | 1.08 s | **1.01 s** |

The car stays much flatter and the rear lands softer, but the front wheels spend longer in the air. That is the trade.

The chosen settings are springs of 20 kN/m front and 15 kN/m rear, and dampers of 2.0 and 5.0 kNs/m. The highest pitch stays under 0.3 rad up to about 137 km/h. With the default settings it passes that near 64 km/h.

## How it works

- Half a car: the body can move up and down and pitch, and each wheel moves on its own.
- A tyre can push on the road but never pull, so its force drops to zero in the air.
- The motion is solved with my own second-order Runge-Kutta code. It matches MATLAB's `ode45` within 0.013 mm.
- A search over 4,356 suspension settings picks the design.

## Run it

Open `crestfall.m` in MATLAB and press Run. The full search takes a while; set `quick = true` near the top for a short check.

## Limits

- It covers up-and-down and pitching motion only, with no steering, grip or air drag.
- Tyre damping is left out, and the start of the crest is assumed to be 5 m along the road.
- The table was recalculated in GNU Octave. The full search was not repeated there.
