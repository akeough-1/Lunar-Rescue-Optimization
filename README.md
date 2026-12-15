# Lunar-Rescue-Optimization
Final Project for AERE 4630, Introduction to Multidisciplinary Design Optimization, Iowa State University

## Project

This project seeks to optimize the rendezvous from one spacecraft to another. It Two-Body Problem dependent simulation where individual bodies can be modeled and limit their gravitational affects to and from their respective focus. Spacecraft can be added that are affected by the gravitational effects of all large bodies in the system. Their paths can be plotted over time, and rendezvous missions can be planned and optimized. See the Report for more details.

### Status

The rendezvous optimization cannot handle interceptions with targets in orbit of another body. Currently, the interceptor must capture around the target's orbital body first. See the `original_scope` branch to see the current state of inter-body rendezvous

## Installation

The pymoo gradient-free optimization software requires an additional download of Microsoft Visual Studio VCTools for Windows operating systems. If you are running this code on a Windows operating system, run the following command in terminal before downloading any other packages:

```winget install Microsoft.VisualStudio.2022.BuildTools --override "--wait --quiet --add Microsoft.VisualStudio.Workload.VCTools --includeRecommended"```

All other packages for this project can be installed by running `python -m pip install -r requirements.txt` from the base directory. I recommend creating a virtual environment in this directory and install all packages there to avoid version conflicts.

## Running a simulation

The main script for this repository is located in `Model/optimizer.py`. Currently, this script is tooled to randomly generate a target in orbit of the Moon and optimize a rendezvous from a generic interceptor orbit.