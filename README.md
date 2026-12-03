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

## Optimization
Objective: compare optimizing for fuel consumption and for mission time
- unnecessary to do multi-objective, label that as future work :)

Constraints:
- opposite of objective (fuel consumption or mission time)
- intercept distance to target
- orbital parameters as necessary to narrow design

Design Variables:
- time before lunar injection burn
    - burn direction
    - burn magnitude
- time before target intercept burn
    - burn direction
    - burn magnitude

Baseline: first burn sequence that fulfills all constraints
- it may be too difficult to auto-generate a baseline that fulfills time or fuel constraint

## Needed Research
Need a way to generate an interception orbit for the baseline. There's probably some paper from the 60's about this.

Cite the textbook for the Astro I course, that's techinally a source for your notes

See if anyone has done anything similar using OpenMDAO, even just the documentation