# Video & Learning Resources

Ordered roughly by when they'll be useful. See `CONCEPTS.md` for the concept map they map onto.

## Start here — building exactly this project

**Alfonso Gonzalez — [Astrodynamics & Space Engineering](https://www.youtube.com/c/AlfonsoGonzalezSpaceEngineering/playlists)**

This is the closest thing to a tutorial for your project. He builds a Python orbital
propagator from scratch, episode by episode, with the code on GitHub.

- [Orbital Mechanics with Python](https://www.youtube.com/playlist?list=PLOIRBaljOV8gn074rWFWYP1dCr2dJqWab) — the main series.
  Notable episodes: [#2 Two-body problem / ODE solvers](https://www.youtube.com/watch?v=7JY44m6eemo),
  [#12 Aerodynamic drag](https://www.youtube.com/watch?v=v4vhBeELv9c)
- [Fundamentals of Orbital Mechanics](https://www.youtube.com/playlist?list=PLOIRBaljOV8hBJS4m6brpmUrncqkyXBjB) — the theory companion.
  [Propagating orbits / 2nd-order ODEs](https://www.youtube.com/watch?v=TzX6bg3Kc0E)
- Code: [github.com/alfonsogonzalez/AWP](https://github.com/alfonsogonzalez/AWP) —
  read this repo's *structure*, not just its formulas. It's a good example of the force-model
  architecture from `CONCEPTS.md` §8.
- [Interactive demo](https://alfonsogonzalez.github.io/AWP/)

**How to use it:** watch an episode, then implement it yourself *before* looking at his code.
Compare afterwards. You learn nothing from typing along.

## Theory — when you want the actual astrodynamics

- **[A Course on Orbital Mechanics and Spacecraft Dynamics](https://www.youtube.com/playlist?list=PL5ebyVGQORm6IUCJIuXGYj21o91Uyrwc4)** —
  full university-level course with downloadable lecture notes. Covers the two-body problem,
  orbital elements, and Kepler's equation properly.
- **[Orbital Mechanics & Astrodynamics Explained](https://www.youtube.com/playlist?list=PL6PnBvxjkMtlh823uzqXomV3zvhgetFE4)** —
  topic-by-topic: Hohmann transfers, Δv budgets, inclination changes.
- **[Angadh Nanjangud — Introduction to Spacecraft Dynamics](https://www.angadhn.com/SpacecraftDynamics/appendix/VideoResources.html)** —
  a curated list of videos organized by topic. Useful index when you get stuck on one concept.

## Intuition first, if the math feels abstract

- **[A Crash Course in Orbital Mechanics](https://www.youtube.com/watch?v=Gp5iHn-J52s)** — condensed overview.
- **[Intro to Orbital Motion & Orbital Mechanics](https://www.youtube.com/watch?v=HE3a_bmEHyo)** — the physics of why orbits work.
- **Scott Manley** (channel) — best intuitive explanations of orbital manoeuvres anywhere.
- **Kerbal Space Program** — not a video, but genuinely the fastest way to build intuition for
  why burning prograde raises the *opposite* side of the orbit. Two hours here saves a week of confusion.

## Later — attitude dynamics (if you go 6-DOF)

- **[Spacecraft Attitude Dynamics & Control](https://www.youtube.com/playlist?list=PLUeHTafWecAXDFDYEwunLL2V2kwqKzkvJ)** —
  full course on 3D rigid body motion, Euler angles, quaternions, control.
- **3Blue1Brown — "Visualizing quaternions"** — the best geometric intuition for quaternions
  that exists. Watch before you write any attitude code.
- **Christopher Lum** (channel) — excellent, careful lectures on kinematics, reference frames,
  and Kalman filtering. Slower paced, very rigorous.

## Numerical methods

- **3Blue1Brown — "Differential equations" series** — what you're actually doing when you integrate.
- **Steve Brunton** (channel) — dynamical systems, numerical integration, and control.
  His ODE-solver and Kalman-filter videos are directly applicable.

## Books (the video stuff will run out)

- **Curtis, *Orbital Mechanics for Engineering Students*** — start here, gentlest.
- **Vallado, *Fundamentals of Astrodynamics and Applications*** — the practical bible;
  algorithms in ready-to-implement pseudocode.
- **Montenbruck & Gill, *Satellite Orbits*** — numerical methods and high-fidelity force models.
