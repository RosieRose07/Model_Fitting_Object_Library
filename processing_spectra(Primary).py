import numpy as np
from conversions import *
from processing import *
from astropy.io import fits
import math
import xarray
import os

skipping = False
BOOKMARK = "Spectra_Metallicity_Fitting/2MASS J05012406-0010452/spectra_2_U20198_2M0501-0010_dagny.fits"
REPORT_DIR = "flagged_spectra.txt"
reasons = {0:"No specified units\n", 1:"Error in processing\n", 2:"Error in fitting\n", 3:"Unexpected result\n"}

hdul = fits.open("Spectra_Metallicity_Fitting/2MASSI J1721039+334415/spectra_3_U11694_1721%2B3344.fits")
hdul.info()

print(hdul[0].data)

#TEST = process_fits("Spectra_Metallicity_Fitting/2MASS J00001354+2554180/spectra_0_viewcontent")

x_conversions = {0: one_to_one, 1: ang_to_micro, 2: cm_to_micro, 3: nm_to_micro, 4: hz_to_micro}
y_conversions = {0: one_to_one, 1:jy_to_micro, 2:flux_ang_to_micro, 3:flux_cm_to_micro, 4:flux_hz_to_micro, 5:flux_watt_to_erg}

object_dir = "Spectra_Metallicity_Fitting"
object_folders = os.listdir(object_dir)
try:
    object_folders.remove('.DS_Store')
except ValueError:
    pass

dest_dir = "Processed_Spectra"

for object_name in object_folders:
    curr_path = os.path.join(object_dir, object_name)
    new_path = os.path.join(dest_dir, object_name) 
    if not os.path.exists(new_path):
        os.makedirs(new_path)
    print(f"\n({object_name})")

    data_files = os.listdir(curr_path)
    try:
        data_files.remove('.DS_Store')
    except ValueError:
        pass
    for spectra in data_files:
        report = open(REPORT_DIR, "a")
        curr_file = os.path.join(curr_path, spectra)
        new_file = os.path.join(new_path, spectra)
        if curr_file == BOOKMARK:
            skipping = False
        if skipping:
            continue
        
        print(spectra)
        input_a = input("Wavelength conversion (0-3): ")
        if input_a == "f":
            report.write(f"{curr_file}\t{reasons[0]}")
            report.close()
            continue
        elif input_a == "s":
            continue
        input_b = input("Flux conversion: (0-5): ")
        input_n = input("Normalization mode: ")
        conversion_x = x_conversions[int(input_a)]
        conversion_y = y_conversions[int(input_b)]
        mode = int(input_n)

        data = []
        file_type = spectra[-4:]
        try:
            if  file_type == ".txt":
                data = process_text(curr_file, conversion_x=conversion_x, conversion_y=conversion_y, normal=mode)
            elif file_type == ".csv":
                data = process_text(curr_file, delim=",", conversion_x=conversion_x, conversion_y=conversion_y, normal=mode)
            else:
                data = process_fits(curr_file, conversion_x=conversion_x, conversion_y=conversion_y, normal=mode)
        except Exception as e:
            report.write(f"{curr_file}\t{reasons[1]}")
            report.close()
            continue
        if len(data) < 5:
            report.write(f"{curr_file}\t{reasons[3]}")
            report.close()
            continue
        
        lines = []
        for line in data:
            lines.append(" ".join(line.astype(str)))
        with open(new_file, "w") as file:
            file.write("\n".join(lines))
            file.close()

report.close()
print("FINISED")
        