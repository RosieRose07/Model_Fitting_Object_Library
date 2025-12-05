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

QUEUE_DIR = "fitting_queue(2).txt"
RESULTS_DIR = "Deliverables/Sononra_Results/fitting_results.json"
ERRORS_DIR = "errors_to_fix.txt"
REPORT_DIR = "Deliverables/unusable_spectra.txt"
MODELS_DIR = "/Volumes/Work Drive/Sonora_Models_L0_Y0"

DEST_A = "Deliverables/Sononra_Results/Best_Fit_Plots/Best_Fits"
DEST_B = "Deliverables/Sononra_Results/Best_Fit_Plots/Out_Range"

class FittingResult:
    def __init__(self, name, model, C, G, params):
        self.spectra_name = name
        self.model_name = model
        self.attributes = params
        self.C_Stat = C
        self.G_Stat = G
    
    def __str__(self):
        return f"{self.spectra_name}\t{self.model_name}\nC={self.C_Stat}\tG={self.G_Stat}\n{self.attributes}\n"
    def to_dict(self):
        return {
            "spectra": self.spectra_name,
            "model": self.model_name,
            "fitting_params": (self.C_Stat, self.G_Stat),
            "object_params": self.attributes
        }
    
class AstroObject:
    def __init__(self, name, results=[]):
        self.name = name
        self.fitting_results = results

    def __str__(self):
        list = f"{self.name}\n"
        for result in self.fitting_results:
            list += result
        return list + "\n"
    def to_dict(self):
        return {
            "name": self.name,
            "fitting_results": self.fitting_results
        }
    

models_folders =  os.listdir(MODELS_DIR)
models_folders = [f for f in models_folders if not f.startswith('.')]
models_comp = {}
for folder in models_folders:
    model_files = os.listdir(os.path.join(MODELS_DIR, folder))
    model_files = [f for f in model_files if not f.startswith('.')]
    models_comp[folder] = model_files
model_names = sum(models_comp.values(), [])

repository = np.genfromtxt("Final_Updated_Repository.csv", delimiter=',', skip_header=1, usecols=(0, 3), dtype=None, encoding=None)
obj_to_temp = {}
for line in repository:
    obj_to_temp[line[0]] = line[1]

def next_model():
    fitting_queue.pop(start_line)
    np.savetxt(QUEUE_DIR, fitting_queue, fmt='%s', newline="")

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

if not os.path.exists(QUEUE_DIR):
    queue = open(QUEUE_DIR, "a")
    object_dir = "Processed_Spectra"
    object_folders = os.listdir(object_dir)
    try:
        object_folders.remove('.DS_Store')
    except ValueError:
        pass
    for object_name in object_folders:
        directory = os.path.join(object_dir, object_name)
        spectra_files = os.listdir(directory)
        try:
            spectra_files.remove('.DS_Store')
        except ValueError:
            pass
        for spectra in spectra_files:
            file = os.path.join(directory, spectra)
            queue.write(file + "\n")
    queue.close()

queue = open(QUEUE_DIR, "r")
fitting_queue = queue.readlines()
queue.close()

results = []

start_line = 0
while len(fitting_queue) > start_line:
    print(len(fitting_queue))
    with open(RESULTS_DIR, 'r') as file:
        try:
            results = json.load(file)
        except json.JSONDecodeError:
            pass

    curr_file = fitting_queue[start_line].strip('\n')
    curr_file = "Processed_Spectra/" + curr_file
    directory = curr_file.split('/')
    object_name = directory[1]
    spectra = directory[2]

    print(f"{object_name}: {spectra}")
    stats = []

    errors = True
    data = np.loadtxt(curr_file)
    data = data[~np.isnan(data[:, 1])]
    data_x = data[:,0]
    data_y = data[:,1]
    data_y = np.nan_to_num(data_y, nan=0.0, posinf=1e10, neginf=-1e10)
    data_y = convolve_v2(data_x, data_y, 700, 1)
    data_e = []
    try:
        data_e = data[:,2]
        data_e = np.nan_to_num(data_e, nan=0.0, posinf=1e10, neginf=-1e10)
        pass
    except IndexError:
        errors = False

    #data_x, data_y, data_e = clip_data(data_x, data_y, data_e)

    if len(data_x) == 0:
        #with open(REPORT_DIR, "a") as file:
        #    file.write("/".join([object_name, spectra]) + "\tOut of range\n")
        next_model()
        continue

    quality = ""
    # quality = input("Quality check (y/n): ")
    if quality == "n":
        fix = open(ERRORS_DIR, "a")
        fix.write(curr_file.replace("Processed_Spectra", "Spectra_Metallicity_Fitting"))
        fix.write('\n')
        fix.close()
        fitting_queue.pop(start_line)
        continue
    
    approx = obj_to_temp[object_name]
    approx = round(approx, -2)
    models = []
    model_folder = ""
    for folder in models_comp.keys():
        s = folder.split('_')
        if approx >= float(s[1]) and approx <= float(s[2]):
            model_folder = folder
            models = models_comp[model_folder]
            break
    
    models_used = []
    invalid_models = 0
    for model in models:
        model_file = os.path.join(MODELS_DIR, os.path.join(model_folder, model))
        s = model.split('_')
        grav = grav_to_std(s[6])
        if grav < 3:
            invalid_models += 1
            continue
        ds = ""
        try:
            ds = xarray.load_dataset(model_file)
        except ValueError:
            invalid_models += 1
            continue
        model_x = ds['wavelength'].to_numpy()
        model_y = ds['flux'].to_numpy()
        if max(model_x.data) == 0:
            invalid_models += 1
            continue
        model_y = np.multiply(model_y, 10e-4)
        models_used.append(model)
        stats.append(fit(data_y, model_y, data_x, model_x, data_e, step=10))
    
    best_fit_stats = sorted(stats, key=lambda x: x[0])[0]
    best_fit_i = stats.index(best_fit_stats)
    best_fit = models_used[best_fit_i]
    s = best_fit.split('_')
    params = [s[2], s[4], grav_to_std(s[6]), s[8], s[10].strip('.nc')]
    params = [float(val) for val in params]
    C = best_fit_stats[1]

    model_dir = find_model(approx, best_fit)
    ds = xarray.load_dataset(model_dir)
    model_x = ds['wavelength']
    model_y = ds['flux']

    k = 10  # Adjust as needed
    model_x = model_x[::k]
    model_y = model_y[::k] 
    model_x, model_y, _ = clip_data(model_x, model_y, min_w=min(data_x), max_w=max(data_x))
    model_x, model_y = remove_duplicates(model_x, model_y)
    
    model_y = np.multiply(model_y, 10e-4)  
    model_y = convolve_v2(model_x, model_y, 200, 1)
    interp_func = interp1d(model_x, model_y, kind='linear', fill_value="extrapolate")
    model_y = interp_func(data_x)

    s = spectra.split('_')
    fig, ax = plt.subplots()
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
    
    #plt.show()
    new_file = "_".join([object_name, "Spectra", s[1]]) + ".png"
    filepath = os.path.join(DEST_B, new_file)
    plt.savefig(filepath)
    
    spectra = spectra + "*"
    res = FittingResult(spectra, best_fit, best_fit_stats[0], best_fit_stats[1], params)
    missing_object = True
    exists = False
    for object in results:
        if object['name'] == object_name:
            fitting_results = object["fitting_results"]
            for i in range(len(fitting_results)):
                result = fitting_results[i]
                if result["spectra"] == spectra:
                    exists = True
                    break
            if exists:
                fitting_results[i] = res.to_dict()
                object["fitting_results"] = fitting_results
            else:
                object["fitting_results"].append(res.to_dict())
            missing_object = False
            break
    if missing_object:
        object = AstroObject(object_name)
        object.fitting_results = [res.to_dict()]
        results.append(object.to_dict())

    with open(RESULTS_DIR, 'w') as file:
        json.dump(results, file, indent=2)

    next_model()

plt.close()