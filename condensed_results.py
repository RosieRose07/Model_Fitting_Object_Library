import matplotlib.pyplot as plt
from astropy.io import fits
import numpy as np
import pandas as pd
import xarray
import json
import os

RESULTS_DIR = "Deliverables/BT_Results/fitting_results.json"

with open(RESULTS_DIR, 'r') as file:
    fitting_results = json.load(file)

repository = np.genfromtxt("Final_Updated_Repository.csv", delimiter=',', skip_header=1, usecols=(0, 1), dtype=None, encoding=None)
obj_to_type = {}
for line in repository:
    obj_to_type[line[0]] = line[1]

object_names = []
spectral_types = []
median_temps = []
median_gravs = []
median_mhs = []

for object in fitting_results:
    name = object["name"]
    spectral_types.append(obj_to_type[name])

    results = object["fitting_results"]
    temps = []
    gravs = []
    mhs = []
    for res in results:
        if res["spectra"][-1] == '*':
            continue
        params = res["object_params"]
        temps.append(params[0])
        gravs.append(params[1])
        mhs.append(params[2])
    if len(temps) == 0:
        for res in results:
            params = res["object_params"]
            temps.append(params[0])
            gravs.append(params[1])
            mhs.append(params[2])
        name = name + '*'
    
    object_names.append(name)
    
    median_temps.append(np.median(temps))
    median_gravs.append(round(np.median(gravs), 1))
    median_mhs.append(round(np.median(mhs), 1))
    pass

data = {
    "Name": object_names,
    "SpT": spectral_types,
    "Teff": median_temps,
    "log g": median_gravs,
    "[M/H]": median_mhs
}

df = pd.DataFrame(data)
print(df)

df.to_csv('Deliverables/BT_Results/results_table.csv', index=False)