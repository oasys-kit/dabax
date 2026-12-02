"""
Utilities for listing and accessing DABAX data files.
"""

def dabax_f0_files():
    """Return the list of available DABAX f0 (form factor) data files."""
    return ["f0_InterTables.dat", "f0_WaasKirf.dat", "f0_xop.dat"]

def dabax_f1f2_files():
    """Return the list of available DABAX f1/f2 (anomalous scattering factor) data files."""
    return ["f1f2_Windt.dat",
            "f1f2_Sasaki.dat",
            "f1f2_Henke.dat",
            "f1f2_EPDL97.dat",
            "f1f2_CromerLiberman.dat",
            "f1f2_Chantler.dat",
            "f1f2_BrennanCowan.dat",
            "f1f2_asf_Kissel.dat",
            "f1f2_WindtWithCompton.dat",
            ]

def dabax_f1f2_base_file(filename):
    """
    Return the DABAX f1f2 table a file derives from, matching the file name with the names of the tables (without
    the extension) as prefixes, the longest first (e.g. "f1f2_WindtWithCompton.dat" -> "f1f2_Windt.dat"), or None.
    The conventions of a table (f1 = total or f1 = f', energy units, columns) also apply to the files derived from it.
    """
    bases = ["f1f2_Windt.dat", "f1f2_Sasaki.dat", "f1f2_Henke.dat", "f1f2_EPDL97.dat", "f1f2_CromerLiberman.dat",
             "f1f2_Chantler.dat", "f1f2_BrennanCowan.dat", "f1f2_asf_Kissel.dat"]
    for base in sorted(bases, key=len, reverse=True):
        if filename.startswith(base[:-4]):
            return base
    return None

def dabax_f1f2_total(filename):
    """
    True if the f1 column of the DABAX f1f2 file is the total f1 = Z + f' (so Z must be subtracted to get f').
    """
    return dabax_f1f2_base_file(filename) in ["f1f2_Windt.dat", "f1f2_Henke.dat", "f1f2_EPDL97.dat",
                                              "f1f2_Chantler.dat", "f1f2_asf_Kissel.dat"]

def dabax_crosssec_files():
    """Return the list of available DABAX cross-section data files."""
    return ["CrossSec_EPDL97.dat",
            "CrossSec_XCOM.dat",
            "CrossSec_BrennanCowan.dat",
            "CrossSec_StormIsrael.dat",
            "CrossSec_McMaster.dat",
            "CrossSec_NIST.dat",                      # does not contain partial cross sections (compton, rayl, photo)
            "CrossSec_NIST_MassEnergyAbsorption.dat", # does not contain partial cross sections (compton, rayl, photo)
            # "CrossSec_PE_Scofield.dat",   # does not contain partial cross sections (compton, rayl, photo)
            ]
