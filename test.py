import numpy as np
import json

QUEUE_DIR = "fitting_queue.txt"
RESULTS_DIR = "Deliverables/Sononra_Results/fitting_results.json"
SPECTRA_DIR = "Processed_Spectra/"

with open(RESULTS_DIR, 'r') as file:
    fitting_results = json.load(file)

for object in fitting_results:
    object_dir = object["name"] + "/"
    results = object["fitting_results"]
    for res in results:
        spectrum = res["spectra"]
        params = res["object_params"]
        if params[2] < 3:
            with open(QUEUE_DIR, 'a') as file:
                file.write(SPECTRA_DIR + object_dir + spectrum + "\n")
