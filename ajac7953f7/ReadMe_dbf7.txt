================================================================================
Title: Tracing the Top-of-the-atmosphere and Vertical Cloud Structure 
       of a fast-rotating late T-dwarf 
Authors: Manjavacas E., Karalidi T., Tan X., Vos J.M., Lew B.W.P., Biller B.A., 
    Oliveros-Gomez N. 
================================================================================
Description of contents: The package contains the J-band photometric, J-band
    spectrophotometric, H-band spectrophotometric and CH4-H2O
    spectrophotometric light curve of 2MASS J00501994-3322402.

    File Name                    Light curve
    -------------                ------------------------
    LC_Jp_Js_Hs.mrt              J-band photometric, J-band spectrophotometric, 
                                    H-band spectrophotometric light curve
    LC_Jp_Js_methane_water.mrt   J-band photometric, J-band spectrophotometric, 
                                    CH4-H2O spectrophotometric light curve

System requirements: The files are formatted according to the machine
    readable format used by the AAS Journals and CDS/VizieR. Specific
    information on the structure of MRT files can be found at:

        AAS: https://journals.aas.org/mrt-overview/
        CDS: http://cds.u-strasbg.fr/doc/catstd.htx

    These files can be read in python using the astropy package:

        from astropy.table import Table
        data = Table.read("LC_Jp_Js_Hs.mrt", format="ascii.cds")

    or with the most recent version of TOPCAT (> Version 4.8)

Additional comments: The first column of the table corresponds to the time
    (hr), the Second corresponds to the normalized flux, and the third to
    the uncertainties of the normalized flux.

================================================================================
