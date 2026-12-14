import os
import pyxdsm.XDSM as xd

# Change `use_sfmath` to False to use computer modern
x = xd.XDSM(use_sfmath=True)

x.add_system("Propogator", xd.FUNC, "Orbit Propogator")
x.add_system("Lambert", xd.FUNC, "Lambert Solver")

x.add_input("Propogator", "t_{wait}, tof")
x.add_input("Lambert", "tof")

x.connect("Propogator", "Lambert", "r_1, r_2")

x.add_output("Propogator", "alt_{min}", side="right")
x.add_output("Lambert", "dV", side="right")

target_dir : str = os.path.dirname(os.path.abspath(__file__)) + "/XDSM_architecture/"

if not os.path.exists(target_dir):
    os.mkdir(target_dir)

x.write("arch", outdir=target_dir)