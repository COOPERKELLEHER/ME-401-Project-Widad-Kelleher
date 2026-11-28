# ME-401-Project-Widad-Kelleher
ME-401-Project-Widad-Kelleher: Super Sonic Aircraft Engine Optimization
Optimizing a Supersonic Engine During Flight — Ramjet-to-Scramjet Transition Analysis

ME 401: Cooper Kelleher & Mo Widad

Project Overview

This repository documents a MATLAB-based engineering analysis of an air-breathing hypersonic propulsion system that changes its operating mode during flight. A ramjet works well from roughly Mach 3 to 5, and a scramjet from roughly Mach 5 to 9. A vehicle that flies through both speed ranges has to switch from one mode to the other somewhere along the way, and its inlet geometry has a large effect on how efficient each mode is.

The project is built around one central engineering question: for a supersonic aircraft that crosses standard Mach thresholds, can the engine be changed mid-flight as a function of Mach number to make it more efficient, and where should that change happen?

To answer it, the engine is modeled as a Brayton cycle with three parts:

Inlet: multi-ramp compression through oblique shocks, plus a terminal normal shock in ramjet mode
Combustor: an energy balance, capped by a maximum allowable burner temperature
Nozzle: isentropic expansion

The model was run along a flight path we built ourselves, and the inlet design and fuel were swept to find the best operating point.

Methods
Flight path: We could not find a published flight trajectory that covered our Mach range, so we built our own flight-path dataset (Mach, altitude and freestream conditions) as a CSV. The rest of the model takes this file as input.
Inlet sweep: We varied the number of compression ramps and the ramp angles to see how total turning angle affects compression, total-pressure recovery and overall efficiency.
Transition sweep: We varied the ramjet-to-scramjet transition Mach number to find the switch point that gives the best performance over the whole flight.
Fuel comparison: We ran the model once with JP-7 and once with hydrogen and compared thrust, specific impulse (Isp), transition point, CO₂ emissions and fuel cost.
Tools: MATLAB for all modeling and plotting. Claude (AI) helped with code scaffolding (see the note below).
Key Findings
Inlet ramps: Efficiency generally improves as the total ramp angle in the inlet increases. There is a limit, though: past a certain point, each added ramp costs more in drag than it gains in efficiency.
Transition point: The best place to switch from ramjet to scramjet is about Mach 5.5.
Fuel choice: JP-7 and hydrogen follow the same trends and switch at the same Mach number.
Hydrogen is about 2.7× more fuel-efficient and produces no CO₂.
JP-7 is denser, easier to store and cheaper per flight.
Reading plots carefully: In a few cases, the efficiency a plot appeared to show was misleading, and a different value was the right one to use. Interpreting each result in physical terms was a key part of the analysis.
Course Connections
Thermodynamics: the Brayton cycle, the combustor energy balance and the efficiency calculations
Fluid Mechanics: compressible flow, meaning oblique and normal shocks in the inlet and isentropic expansion in the nozzle
Heat Transfer: the design limits, mainly the maximum burner temperature
Engineering Systems & Applications: how we approached the problem as a system and documented the process
Repository Structure
Folder	Contents
deliverables/	Final MATLAB code, figures, the flight-path CSV and presentation materials
meta/	Project planning, team information and notes on AI use
project_log/	Dated entries that track our progress, decisions and changes to the model
Limitations & Future Work
Add vehicle drag and wall heat transfer, so the inlet design and switch point are chosen by whether the vehicle can actually accelerate and survive the heating, not by engine efficiency alone.
Model durability, material strength and vehicle reusability under repeated flights.
Replace the self-built flight path with real trajectory data if suitable data becomes available.
Build a physical or simulated test setup to check the recommended inlet and transition settings.
Notes on AI-Assisted Development

This project used AI assistance (Claude) for research, code scaffolding and early model structure. The AI-generated code was reviewed, debugged and refined by the team over many iterations, and every equation, assumption and result was checked independently. Our guiding principle: every model built with AI assistance has to be something we can explain and reproduce ourselves, without the AI.
