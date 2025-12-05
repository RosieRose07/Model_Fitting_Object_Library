import matplotlib.pyplot as plt
from astropy.io import fits
import numpy as np
import unicodeit
import xarray
import json
import os
from processing import *
from conversions import *
from mpl_toolkits.axes_grid1.axes_divider import make_axes_locatable

RESULTS_DIR = "Deliverables/fitting_results.json"
SPECTRA_DIR = "Processed_Spectra"
MODELS_DIR = "/Volumes/Work Drive/Sonora_Models_L0_Y0"

DEST_A = "Deliverables/Best_Fit_Plots/Best_Fits"
DEST_B = "Deliverables/Best_Fit_Plots/Second_Bests"

models_folders =  os.listdir(MODELS_DIR)
try:
    models_folders.remove('.DS_Store')
except ValueError:
    pass
models_comp = {}
models_folders = [f for f in models_folders if not f.startswith('.')]
for folder in models_folders:
    
    model_files = os.listdir(os.path.join(MODELS_DIR, folder))
    model_files = [f for f in model_files if not f.startswith('.')]
    models_comp[folder] = model_files
model_names = sum(models_comp.values(), [])

def find_model (temp, file):
    model_folder = ""
    for folder in models_comp.keys():
        s = folder.split('_')
        if temp >= float(s[1]) and temp <= float(s[2]):
            model_folder = folder
            models = models_comp[model_folder]
            break

    model_dir = "/".join([MODELS_DIR, model_folder, file])
    return model_dir

with open(RESULTS_DIR, 'r') as file:
    fitting_results = json.load(file)

for object in fitting_results:
    object_name = object["name"]
    results = object["fitting_results"]
    for res in results:
        spectra_name = res["spectra"]
        params = res["object_params"]
        C = res["fitting_params"][1]

        temp = params[1]
        model_dir = find_model(temp, res["model"])
        data_dir = "/".join([SPECTRA_DIR, object_name, spectra_name.strip("*")])

        data = np.loadtxt(data_dir)
        data = data[~np.isnan(data[:, 1])]
        data_x = data[:,0]
        data_y = data[:,1]
        data_y = np.nan_to_num(data_y, nan=0.0, posinf=1e10, neginf=-1e10)
        

        ds = xarray.load_dataset(model_dir)
        model_x = ds['wavelength']
        model_y = ds['flux']

        k = 10  # Adjust as needed
        model_x = model_x[::k]
        model_y = model_y[::k]
        model_x, model_y = remove_duplicates(model_x.to_numpy(), model_y.to_numpy())
        data_x, data_y, _ = remove_outliers(data_x, data_y)
        
        interp_func = interp1d(model_x, model_y, kind='quadratic', fill_value="extrapolate")
        model_y = interp_func(data_x)
        model_y = np.multiply(model_y, 10e-4)

        fig, ax = plt.subplots()
        s = spectra_name.split('_')
        fig.suptitle(object_name + " Spectra #" + s[1])  
        d=make_axes_locatable(ax)
        ax_r = d.append_axes('bottom', '15%')
        ax_r.set_xlabel(unicodeit.replace("Wavelength (\mum)"))
        ax_r.set_ylabel("O - E")
        ax.set_ylabel(unicodeit.replace("Flux (erg/cm^2/s/\mum)"))

        res = np.subtract(data_y, model_y * C)
        model_label = "Teff=" + str(params[1]) + ", log g=" + str(params[2]) + ", [M/H]=" + str(params[3])
        line = ax.plot(data_x, model_y*C, alpha=0.8, c='b', label=model_label)
        ax_r.plot(data_x, res, alpha=0.8, c='b')
        dline = ax.plot(data_x, data_y, c='k', label="Data")

        ax_r.axhline(linestyle='--', c='k')
        ax.legend(loc="upper left")

        new_file = "_".join([object_name, "Spectra", s[1]]) + ".png"
        second = spectra_name[-1] == '*'
        if second:
            filepath = os.path.join(DEST_B, new_file)
        else:
            filepath = os.path.join(DEST_A, new_file)
        plt.savefig(filepath)

plt.close()