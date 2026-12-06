# Lunar-Rescue-Optimization
Final Project for AERE 4630, Introduction to Multidisciplinary Design Optimization, Iowa State University

## Background
The objective of the project is to opimize an orbital rendevous with a stranded vehicle in lunar orbit, from a Low-Earth orbit.

## Scope
The design characteristics of the inteceptor are fixed
- thrust is constant
- mass DOES change as fuel burned

The orbit of the target vehicle is randomly generated at initialization
- constrained to be realistic, but potentially eccentric orbit of the Moon

The Earth and Moon are considered spherical

Interceptor initial orbit and position are the same every time

The baseline and optimized flight path will always consist of exactly three burns, Lunar injection, target interception, and rendevous cancel
- there would be at least one more burn after to return to Earth, but this is not considered in the optimization

Each thrust is treated as instantaneous - not over time

## Optimization
Objective: compare optimizing for fuel consumption and for mission time
- unnecessary to do multi-objective, label that as future work :)

Constraints:
- opposite of objective (fuel consumption or mission time)
- intercept distance to target
- orbital parameters as necessary to narrow design

Design Variables:
- time before lunar injection burn
    - burn dVx, dVy, dVz
- time before target intercept burn
    - burn dVx, dVy, dVz

Baseline: first burn sequence that fulfills all constraints
- it may be too difficult to auto-generate a baseline that fulfills time or fuel constraint