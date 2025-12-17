import matplotlib.pyplot as plt
from os.path import join
import numpy as np
import ofreaders
import h5py

plt.style.use('tableau-colorblind10')
plt.rc("text", usetex=True)
plt.rcParams.update({"font.size": 8})
plt.rcParams.update({"axes.grid" : True, "grid.color": "#DDDDDD",
                     "grid.linestyle" : "dashed"})


# Path with the simulation cases
DATA = ".."

# Path for saving figures
SAVE_PATH = join("..", "figures")

# Case directories
case_names = ["M1", "M1_cfl02", "M1_cfl01"]

colors = ["C4", "C5", "C6"]

labels = ["CFL=0.5", "CFL=0.2", "CFL=0.1"]

FIGSIZE = (5, 2.5)

# Viscosity
nu = 5e-5
# %% Load DNS data
dns_mean = np.genfromtxt(join(DATA, "dns", "LM_Channel_1000_mean_prof.dat"), comments="%")
dns_fluct = np.genfromtxt(join(DATA, "dns", "LM_Channel_1000_vel_fluc_prof.dat"), comments="%")
dns_omega = np.genfromtxt(join(DATA, "dns", "LM_Channel_1000_vor_pres_fluc_prof.dat"), comments="%")
dns_budget = np.genfromtxt(join(DATA, "dns", "LM_Channel_1000_RSTE_k_prof.dat"), comments="%")

dns_spectra = h5py.File(join(DATA, "dns", "LM_Channel_1000_1d_energy_spectra.h5"), "r")

dns_lz = dns_spectra["Lz"][0]
dns_lx = dns_spectra["Lx"][0]
dns_yplus = dns_spectra["Y_plus"][:]
dns_kz = dns_spectra["kz"][:]
dns_z_spectrum_u = dns_spectra["Euu_kz"][:]
dns_z_spectrum_v = dns_spectra["Evv_kz"][:]
dns_z_spectrum_w = dns_spectra["Eww_kz"][:]

dns_utau = 5.00256e-02

#%%

def read_data():
    times = ["750", "750", "750"]
    cases = {}

    for i, name in enumerate(case_names):
        cases[name] = {}
        time = times[i]

        cases[name]["y"] = np.genfromtxt(join(DATA, name, "postProcessing", "collapsedFields",
                                           time, "UMean_X.xy"))[:, 0]
        cases[name]["u"] = np.genfromtxt(join(DATA, name,"postProcessing", "collapsedFields",
                                           time, "UMean_X.xy"))[:, 1]

        cases[name]["uu"] = np.genfromtxt(join(DATA, name,"postProcessing", "collapsedFields",
                                            time, "UPrime2Mean_XX.xy"))[:, 1]
        cases[name]["vv"] = np.genfromtxt(join(DATA, name,"postProcessing", "collapsedFields",
                                            time, "UPrime2Mean_YY.xy"))[:, 1]
        cases[name]["ww"] = np.genfromtxt(join(DATA, name,"postProcessing", "collapsedFields",
                                            time, "UPrime2Mean_ZZ.xy"))[:, 1]
        cases[name]["uv"] = np.genfromtxt(join(DATA, name,"postProcessing", "collapsedFields",
                                            time, "UPrime2Mean_XY.xy"))[:, 1]

        cases[name]["tau"] = 0.5 * nu / cases[name]["y"][1] * (cases[name]["u"][1] + cases[name]["u"][-2])

        cases[name]["utau"] = np.sqrt(cases[name]["tau"])
        cases[name]["delta_nu"] = nu / cases[name]["utau"]
        cases[name]["y+"] = cases[name]["y"] / cases[name]["delta_nu"]

    return cases

cases = read_data()
#%%
plt.figure(figsize=FIGSIZE)
plt.subplot(121)
for i, name in enumerate(case_names):
    plt.semilogx(cases[name]["y+"], cases[name]["uu"]/cases[name]["utau"]**2,
             lw=1, color= colors[i], label=labels[i])

    plt.plot(cases[name]["y+"], cases[name]["uv"]/cases[name]["utau"]**2, '--',
              lw=1, color= colors[i])


plt.plot(dns_mean[:, 1], dns_fluct[:, 2], 'k', lw=1, label="DNS")
plt.plot(dns_mean[:, 1], dns_fluct[:, 5], '--k', lw=1)
plt.xlim(1, 1000)
plt.ylim(-1, 12)
plt.ylabel(r"$\overline {u'u'}$, $\overline {u'v'}$")
plt.xlabel(r"$y^+$")
plt.legend()

plt.subplot(122)
for i, name in enumerate(case_names):
    plt.semilogx(cases[name]["y+"], cases[name]["vv"]/cases[name]["utau"]**2, '--',
             lw=1, color=colors[i])
    plt.plot(cases[name]["y+"], cases[name]["ww"]/cases[name]["utau"]**2, '-.',
             lw=1, color=colors[i])


plt.plot(dns_mean[:, 1], dns_fluct[:, 3], '--k', lw=1)
plt.plot(dns_mean[:, 1], dns_fluct[:, 4], '-.k', lw=1)
plt.xlim(1, 1000)
plt.ylim(0, 2.5)
plt.ylabel(r"$\overline {v'v'}$, $\overline {w'w'}$")
plt.xlabel(r"$y^+$")

plt.tight_layout()
plt.savefig(join(SAVE_PATH, "figure_20.pdf"), bbox_inches='tight', pad_inches=0.02)