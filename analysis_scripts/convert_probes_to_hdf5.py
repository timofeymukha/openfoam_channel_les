""" Provides an example of how to use ofreaders to convert the ascii probe file
to hdf5.

"""
from os.path import join
import ofreaders

# %%

DATA = ".."

CASE = "M1"

# %%

u = ofreaders.Probes.read(join(DATA, CASE, "postProcessing", "probes", "250", "U"))
u.save_to_hdf5(join(DATA, CASE, "probes_u.hdf5"))

p = ofreaders.Probes.read(join(DATA, CASE, "postProcessing", "probes", "250", "p"))
p.save_to_hdf5(join(DATA, CASE, "probes_p.hdf5"))