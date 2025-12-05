import numpy as np
from conversions import *
from processing import *
from astropy.io import fits
import math
import xarray
import os
REPORT_DIR = "flagged_spectra.txt"
reasons = {0:"No specified units\n", 1:"Error in processing\n", 2:"Improper format\n", 3:"Inquiry\n"}

x_conversions = {0: one_to_one, 1: ang_to_micro, 2: cm_to_micro, 3: nm_to_micro, 4: hz_to_micro}
y_conversions = {0: one_to_one, 1:jy_to_micro, 2:flux_ang_to_micro, 3:flux_cm_to_micro, 4:flux_hz_to_micro, 5:flux_watt_to_erg}

report_file = open(REPORT_DIR, "r")
report = report_file.readlines()
report_file.close()
report = [line.split("\t") for line in report]

unusable = []
error_fixes = []
for line in report:
    if line[1] == reasons[0]:
        error_fixes.append(line[0])
    """elif line[1] == reasons[0]:
        error_fixes.append(line[0])"""

reportA_name = "Deliverables/REPORT_unusable_spectra.txt"
unusable = np.array(unusable)
if not os.path.exists(reportA_name):
    np.savetxt(reportA_name, unusable, fmt='%s')

reportB_name = "errors_to_fix.txt"
error_fixes = np.array(error_fixes)
if not os.path.exists(reportB_name):
    np.savetxt(reportB_name, error_fixes, fmt='%s')
else:
    reportB = open(reportB_name, "r")
    error_fixes = reportB.readlines()
    reportB.close()
start_line = 0

def error_handled():
    file_dir = error_fixes.pop(start_line)
    with open("fitting_queue.txt", "a") as file:
        file.write(file_dir)
    np.savetxt(reportB_name, error_fixes, fmt='%s', newline="")

object_dir = "Spectra_Metallicity_Fitting"
dest_dir = "Processed_Spectra"

while len(error_fixes) > start_line:
    curr_file = error_fixes[start_line].strip('\n')
    directory = curr_file.split('/')
    new_file = curr_file.replace(object_dir, dest_dir)
    object_name = directory[1]
    spectra = directory[2]

    print(f"{object_name}: {spectra}")

    input_a = input("Wavelength conversion (0-3): ")
    if input_a == "s":
        start_line += 1
        continue
    elif input_a == "f":
        reportA = open(reportA_name, "a")
        reportA.write(f"\n{curr_file}\t{reasons[2]}")
        reportA.close()
        error_handled()
        continue
    elif input_a == "i":
        reportA = open(reportA_name, "a")
        reportA.write(f"\n{curr_file}\t{reasons[3]}")
        reportA.close()
        error_handled()
        continue
    input_b = input("Flux conversion: (0-5): ")
    input_n = input("Normalization mode: ")
    conversion_x = x_conversions[int(input_a)]
    conversion_y = y_conversions[int(input_b)]
    mode = 0
    try:
        mode = int(input_n)
    except ValueError:
        mode = float(input_n)

    data = []
    file_type = spectra[-4:]
    if  file_type == ".txt":
        data = process_text(curr_file, conversion_x=conversion_x, conversion_y=conversion_y, normal=mode)
    elif file_type == ".csv":
        data = process_text(curr_file, delim=",", conversion_x=conversion_x, conversion_y=conversion_y, normal=mode)
    else:
        data = process_fits(curr_file, conversion_x=conversion_x, conversion_y=conversion_y, normal=mode)
    
    lines = []
    for line in data:
        lines.append(" ".join(line.astype(str)))
    with open(new_file, "w") as file:
        file.write("\n".join(lines))
        file.close()

    error_handled()

print("FINISED")
        