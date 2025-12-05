import math

# Default
def one_to_one (unit, unit2=1):
    return unit

# Wavelength conversions
def hz_to_micro (hz):
    return round(2.99792458E+14 / hz, 3)

def ang_to_micro (angstrom):
    return round(angstrom * 0.0001, 3)

def hz_to_ang (hz):
    c = 3e10  # Speed of light in cm/s
    wavelength_cm = c / hz  # Wavelength in cm
    wavelength_angstrom = wavelength_cm * 1e8  # Convert to Ångström
    return round(wavelength_angstrom, 3)

def cm_to_micro (cm):
    return round(cm * 1e4, 3)

def nm_to_micro (nm):
    return round(nm * 0.001, 3)
# Flux conversions
def flux_hz_to_jy (flux, hz):
    return flux * 1.0E+23

def flux_ang_to_jy (flux, ang):
    return 3.33564095E+04 * flux * ang ** 2

def flux_ang_to_micro(flux_ang, ang=0):
    conversion_factor = 1e4  # 10^4 angstroms in a micron
    flux_erg_cm2_s_microns = flux_ang * conversion_factor
    return flux_erg_cm2_s_microns

def flux_hz_to_micro(flux_hz, hz):
    jy = flux_hz_to_jy(flux_hz, hz)
    micro = hz_to_micro(hz)
    return jy_to_micro(jy, micro)

def jy_to_micro(flux_jy, micro):
    # Constants
    jy_to_erg_cm2_s_hz = 1e-23  # 1 Jy = 10^-23 erg/cm^2/s/Hz
    c = 3e10  # Speed of light in cm/s
    wavelength_cm = micro * 1e-4  # Convert microns to cm
    
    # Convert Jy to erg/cm^2/s/Hz
    flux_erg_cm2_s_hz = flux_jy * jy_to_erg_cm2_s_hz
    
    # Convert erg/cm^2/s/Hz to erg/cm^2/s/microns
    flux_erg_cm2_s_microns = flux_erg_cm2_s_hz * c / (wavelength_cm ** 2)
    return flux_erg_cm2_s_microns
    
def flux_cm_to_micro(flux_cm, micro):
    return flux_cm*10e-4

def jy_to_cm(flux_jy, micro):
    flux_micro = jy_to_micro(flux_jy, micro)
    return flux_micro*10e4

def flux_watt_to_erg(flux_watt, micro):
    return flux_watt * 1000

def grav_to_std(grav):
    g = float(grav)
    return round(math.log(g, 10)*4)/4