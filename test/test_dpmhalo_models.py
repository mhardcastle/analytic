import os
from multiprocessing import Pool

import matplotlib.pyplot as plt
import numpy as np

from solver import Evolve_RG
from synch_constants import *


def run_env(env):
    env.filename = f"save_{env.model}_{np.log10(env.Q):.1f}_{np.log10(env.m500):.1f}.pickle"
    if os.path.isfile(env.filename):
        print(f"Loading in existing file {env.filename}")
        newenv = Evolve_RG.load(env.filename)
        newenv.Q = env.Q
        newenv.model = env.model
        newenv.filename = env.filename
        env = newenv
    else:
        print(
            f"solving model {env.model} for jet power {Q} W and mass {M500:e} solar"
        )
        env.solve(env.Q, tv)
        env.findb()
        env.findsynch(150e6)
        env.findcorrection((150e6,))
    return env


tmin = 10**-5
tmax = 300
tv = np.logspace(np.log10(tmin), np.log10(tmax), 100) * Myr

envs = []
for Q in [1e37, 1e38, 1e39]:
    for M500 in [1e13, 1e14, 1e15]:
        envs.append(Evolve_RG(env_type="universal", M500=M500, z=0.05))
        envs[-1].model = "UPP"
        envs[-1].Q = Q

        for i in range(1, 4):
            envs.append(
                Evolve_RG(
                    env_type="DPMhalo",
                    M500=M500,
                    model=f"Model{i}",
                    z=0.05,
                    temp_type="profile",
                    cutoff=1e-2,
                )
            )
            envs[-1].Q = Q

with Pool() as pool:
    results = pool.map(run_env, envs)

colors = {
    "UPP": "red",
    "Model1": "blue",
    "Model2": "green",
    "Model3": "orange",
}
ls = {1e13: ":", 1e14: "--", 1e15: "-"}

for env in results:
    plt.plot(
        env.R / kpc,
        env.synch * env.corrs[:, 0],
        label=f"{np.log10(env.m500):.1f} {env.model}"
        if env.Q == 1e39
        else "",
        color=colors[env.model],
        ls=ls[env.m500],
    )
    if not os.path.isfile(env.filename):
        env.save(env.filename)

plt.legend(loc=0)
plt.xscale("log")
plt.yscale("log")
plt.show()
