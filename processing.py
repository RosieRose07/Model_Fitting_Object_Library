import numpy as np
import matplotlib.pyplot as plt
from conversions import one_to_one
from astropy.io import fits
from scipy.interpolate import interp1d
import math
import xarray
from scipy.ndimage import uniform_filter1d
from astropy.convolution import convolve_fft, Gaussian1DKernel

DEBUG = False

calib = np.loadtxt("Spex_Calibration.txt")
calib = calib.T

def convolve_v2(w_grid, f_grid, R, sample):
    ## Define a logarithmic wavelength grid
    w_logmin = np.log10(np.nanmin(w_grid))
    w_logmax = np.log10(np.nanmax(w_grid))
    N = np.size(w_grid) * sample
    w_loggrid = np.logspace(w_logmin, w_logmax, num = N)

    ## Calculate the standard deviation of the Gaussian kernel
    R_grid = (w_loggrid[1:-1] + w_loggrid[0:-2]) / (w_loggrid[1:-1] - w_loggrid[0:-2]) / 2
    sigma = np.median(R_grid) / R
    if sigma < 1:
        sigma = 1

    ## Interpolate the models onto the log grid, convolve them, and interpolate the results onto the original grid
    interp_func = interp1d(w_grid, f_grid, kind='linear', fill_value="extrapolate")
    f_log = interp_func(w_loggrid)
    gauss = Gaussian1DKernel(stddev = sigma)
    f_conv = convolve_fft(f_log, gauss)
    interp_func = interp1d(w_loggrid, f_conv, kind='linear', fill_value="extrapolate")
    f_smooth = interp_func(w_grid)

    return f_smooth

def get_wavelengths(fits_file):
    with fits.open(fits_file) as hdul:
        header = hdul[0].header  # Modify index if spectra is in another extension
        data = hdul[0].data
        npix = data.shape[-1]  # Number of pixels in dispersion direction

        # Read WCS keywords
        w0 = header.get('CRVAL1', 0)  # Reference wavelength
        dw = header.get('CDELT1', 1)  # Wavelength increment per pixel
        r = header.get('CRPIX1', 1)   # Reference pixel
        
        if 'CD1_1' in header:  # CD matrix instead of CDELT1
            dw = header['CD1_1']
        
        # Compute wavelengths for linear dispersion
        wavelengths = w0 + (np.arange(1, npix+1) - r) * dw
        
        return wavelengths

def process_fits(file, conversion_x=one_to_one, conversion_y=one_to_one, normal=0):
    lines = []
    e = 0
    errors = True
    hdul = None
    try:
        hdul = fits.open(file)
    except Exception as e:
        print(f"Error: {e}")
    header = hdul[0].header
    data = hdul[e].data
    if data is None:
        e += 1
        data = hdul[e].data
    hdul.close()
    data_type = str(type(data))
    fits_file = data_type == "<class 'astropy.io.fits.fitsrec.FITS_rec'>"
    equispec = True
    try:
        equispec = header['WAT0_001'] == 'system=equispec'
    except KeyError:
        equispec = False

    wave = []
    flux = []
    error = []
    shape = np.shape(data)
    if fits_file == True:
        wave = data.field(0)
        flux = data.field(1)
        try:
            error = data.field(2)
        except IndexError:
            errors = False
    elif equispec or len(shape) == 1:
        wave = get_wavelengths(file)
        if len(shape) == 1:
            flux = data
            errors = False
        elif len(shape) == 3:
            flux = data[2][0]
            error = data[3][0]
        elif len(shape) == 2:
            flux = data[0]
            errors = False
    else:
        if shape[0] > 5:
            data = data.T
        wave = data[0]
        flux = data[1]
        try:
            error = data[2]
        except IndexError:
            errors = False

    flux = [conversion_y(a, b) for a, b in zip(flux, wave)]
    if errors:
        error = [conversion_y(a, b) for a, b in zip(error, wave)]
        wave = [conversion_x(a) for a in wave]
        if normal == 1:
            fit_stat = fit(calib[1], flux, calib[0], wave, data_e=calib[2])
            C = fit_stat[1]
            flux  = [val*C for val in flux]
            error  = [val*C for val in error]
        elif normal > 1:
            flux = [normal*val for val in flux]
            error = [normal*val for val in error]
        lines = np.vstack((wave, flux, error)).T
    else:
        wave = [conversion_x(a) for a in wave]
        if normal == 1:
            fit_stat = fit(calib[1], flux, calib[0], wave)
            C = fit_stat[1]
            flux = [val*C for val in flux]
        elif normal > 1:
            flux = [normal*val for val in flux]
        lines = np.vstack((wave, flux)).T
    
    # Replace block of repeating flux with the average
    i = 0
    count = 1

    while i <= len(lines):
        if i != len(lines) and lines[i][0] == lines[i-1][0]:
            count += 1
        elif count > 1:
            values_y = np.array(lines)[i-count:i, 1].flatten()
            lines[i-1][1] = sum(values_y)/count
            if errors:
                values_e = np.array(lines)[i-count:i, 2].flatten()
                lines[i-1][2] = sum(values_e)/count
            lines = np.delete(lines, np.s_[i-count:i-1], axis=0)
            i -= (count - 1)
            count = 1
        i += 1
    
    final_data = sorted(lines, key=lambda x: x[0])
    return final_data

def process_text (file, delim=None, usecols=None, conversion_x=one_to_one, conversion_y=one_to_one, normal=0):
    lines = []
    comments = "#/\\|\n"
    errors = True
    try:
        lines = np.loadtxt(file, delimiter=delim, usecols=usecols, comments=comments)
    except ValueError:
        f = open(file, "r")
        lines = f.readlines()
        # Remove file description
        for i in range(len(lines)):
            start = lines[0][0]
            if comments.find(start) != -1:
                lines.pop(0)
            else:
                break
            
        # Parse columns into float arrays
        for i in range(len(lines)):
            lines[i] = lines[i].strip(' ')
            lines[i] = lines[i].strip('\n')
            values = lines[i].split(delim)
            
            # Removes additional spaces
            values = [i for i in values if i != '']
            lines[i] = [float(val.replace('D', 'e')) for val in values]
            if len(lines[i]) == 0:
                lines.pop(i)
        
    lines = np.array(lines).T
    wave = lines[0]
    flux = lines[1]
    error = []
    if len(lines) > 2:
        error = lines[2]
    else:
        errors = False
    
    flux = [conversion_y(a, b) for a, b in zip(flux, wave)]
    if errors:
        error = [conversion_y(a, b) for a, b in zip(error, wave)]
        wave = [conversion_x(a) for a in wave]
        if normal == 1:
            fit_stat = fit(calib[1], flux, calib[0], wave, data_e=calib[2])
            C = fit_stat[1]
            flux = [val*C for val in flux]
            error = [val*C for val in error]
        elif normal > 1:
            flux = [normal*val for val in flux]
            error = [normal*val for val in error]
        lines = np.vstack((wave, flux, error)).T
    else:
        wave = [conversion_x(a) for a in wave]
        if normal == 1:
            fit_stat = fit(calib[1], flux, calib[0], wave)
            C = fit_stat[1]
            flux = [val*C for val in flux]
        elif normal > 1:
            flux = [normal*val for val in flux]
        lines = np.vstack((wave, flux)).T

    # Replace block of repeating flux with the average
    i = 0
    count = 1

    while i <= len(lines):
        if i != len(lines) and lines[i][0] == lines[i-1][0]:
            count += 1
        elif count > 1:
            values_y = np.array(lines)[i-count:i, 1].flatten()
            lines[i-1][1] = sum(values_y)/count
            if errors:
                values_e = np.array(lines)[i-count:i, 2].flatten()
                lines[i-1][2] = sum(values_e)/count
            lines = np.delete(lines, np.s_[i-count:i-1], axis=0)
            i -= (count - 1)
            count = 1
        i += 1

    final_data = sorted(lines, key=lambda x: x[0])
    return final_data

def fit (data_y, model_y, data_x, model_x, data_e=[], step=1):
    errors = len(data_e) > 0
    k=step
    model_x = model_x[::k]
    model_y = model_y[::k]
    model_x, model_y, _ = clip_data(model_x, model_y, min_w=min(data_x), max_w=max(data_x))
    model_x, model_y = remove_duplicates(model_x, model_y)

    model_y = convolve_v2(model_x, model_y, 200, 1)
    interp_func = interp1d(model_x, model_y, kind='linear', fill_value="extrapolate")
    model_y = interp_func(data_x)
    

    # Sets weights
    rolled = np.roll(data_x, 1)
    w = np.subtract(data_x, rolled)
    w[0] = w[1]

    G = 0
    C = 0

    errors = len(data_e) > 0
    if errors:
        floor_value = 0.01 * np.mean(data_e[data_e > 0])  # 1% of the mean
        data_e[data_e == 0] = floor_value

        data_e2 = np.power(data_e, 2)
        
        C = abs(sum(np.multiply(np.divide(np.multiply(data_y, model_y), data_e2),w)) / sum(np.multiply(np.divide(np.power(model_y, 2), data_e2),w)))
        G = sum(np.multiply(np.power(np.divide(np.subtract(data_y, model_y * C), data_e), 2), w))
    else:
        floor_value = 0.01 * np.mean(data_y[data_y > 0])  # 1% of the mean
        data_y[data_y == 0] = floor_value

        C = abs(sum(np.multiply(np.multiply(data_y, model_y), w)) / sum(np.multiply(np.power(model_y, 2), w)))
        G = sum(np.multiply(np.power(np.divide(np.subtract(data_y, model_y * C), data_y), 2), w))

    """fig, ax = plt.subplots()
    ax.plot(data_x, data_y)
    ax.plot(data_x, model_y*C)
    plt.show()"""

    return G, C

def dist_normalize (flux, distance):
    flux_ref = flux * (distance/10)**2
    return flux_ref

def remove_duplicates(arr1, arr2):
  seen = set()
  new_arr1 = []
  new_arr2 = []
  for i in range(len(arr1)):
    element = arr1[i]
    if element not in seen:
      seen.add(element)
      new_arr1.append(element)
      new_arr2.append(arr2[i])
  return new_arr1, new_arr2

def clip_data(data_x, data_y, data_e=[], min_w=0.6, max_w=2.5):
    """Removes outliers from both data_y and data_e based on the IQR method."""
    data_x = np.array(data_x)
    data_y = np.array(data_y)
    data_e = np.array(data_e)

    errors = len(data_e) > 0
    mask = (data_x >= min_w) & (data_x <= max_w)

    new_x = data_x[mask]
    new_y = data_y[mask]
    new_e = []
    if errors:
        new_e = data_e[mask]

    return new_x, new_y, new_e