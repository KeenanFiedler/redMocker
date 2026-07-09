"""
find_photoz.py

Post-processing script to estimate photometric redshifts (zred) for mock galaxies 
produced by the HOD framework. This script processes chunks of redMaPPer galaxy catalogs 
in parallel, evaluates red-sequence color models calibrated on DES data, and outputs 
a unified photometric redshift file for subsequent analysis.

Command-line Arguments:
    sys.argv[1] (num)      : String or integer specifying the catalog chunk identifier.
    sys.argv[2] (alphastr) : String specifying the HOD model configuration or parameter directory.

Input Format:
    A directory containing text/binary redMaPPer sub-catalogs formatted for photo-z estimation:
    /spiffball/kfiedler/compare_des/<alphastr>/redmapper_catalogs/<num>/

Output Format:
    A compressed HDF5 file storing spatial parameters, true parameters, and 
    calculated red-sequence photometric redshift parameters (zred, errors, and likelihoods):
    /spiffball/kfiedler/compare_des/<alphastr>/photoz/<num>.h5
"""

import redmapper
import multiprocessing as mp
from time import time
import numpy as np
import h5py as h5
import os
import sys 

num = sys.argv[1]
alphastr = sys.argv[2]

def get_file_names(directory):
    """
    Gets a list of file names in the specified directory.

    Parameters:
        directory (str): The path to the directory being read.

    Returns:
        list: A list of filenames found inside the target directory.
    """
    file_names = []
    for filename in os.listdir(directory):
        if os.path.isfile(os.path.join(directory, filename)):
            file_names.append(filename)
    return file_names

def runner(filename):
    """
    Worker task executed across a multiprocessing pool. Loads an individual redMaPPer 
    galaxy catalog chunk, initializes empty zred schema extensions, applies pre-calibrated 
    DES red sequence color parameters, and executes the photo-z derivation engine.

    Parameters:
        filename (str): The filename string of the sub-catalog chunk to be processed.

    Returns:
        redmapper.GalaxyCatalog: The processed catalog object containing photo-z fields.
    """
# open gals and add new columns
    galaxies = redmapper.GalaxyCatalog.from_galfile("/spiffball/kfiedler/compare_des/" + alphastr + "/redmapper_catalogs/" + num + "/" + filename)
    galaxies.add_zred_fields(4)

    # add color model to zreds from cardinal
    color_model = redmapper.RedSequenceColorPar('/spiffball/kfiedler/des/redmagic/cal_colors/des_cal_iter3_pars.fit')
    zreds_computer = redmapper.ZredColor(color_model)

    # compute the zred
    t1 = time()
    zreds_computer.compute_zreds(galaxies)
    t2 = time()
    print(str(round(t2-t1)) + " Seconds to compute")
    return galaxies

def run_file(num):
    """
    Main orchestrator function. Scans the input repository directory, maps individual files 
    to a multiprocessing worker pool, concatenates distributed galaxy catalog objects, 
    and packages the true and computed photometric properties into a compressed HDF5 structure.

    Parameters:
        num (str): The configuration chunk identifier passed from command line args.
    """
    t0 = time()

    # Get file names in directory and remove master table

    filenames = get_file_names("/spiffball/kfiedler/compare_des/" + alphastr + "/redmapper_catalogs/" + num)[:-1]
    pool = mp.Pool(processes=50)
    results = pool.map(runner, filenames)


    galaxies = results[0]
    for i in range(len(results)):
        if i != 0:
            galaxies.append(results[i])

    t3 = time()
    print("Total Runtime: " + str(t3-t0))
    # save

    ids = galaxies.id
    ra = galaxies.ra
    dec = galaxies.dec
    mag = galaxies.mag
    mag_err = galaxies.mag_err
    sim_chisq = galaxies.sim_chisq
    ztrue = galaxies.ztrue
    m200 = galaxies.m200
    central = galaxies.central
    halo_id = galaxies.halo_id
    print('Original Values reloaded')
    #extra photo z calc
    zred = galaxies.zred
    zred_e = galaxies.zred_e
    zred2 = galaxies.zred2
    zred2_e = galaxies.zred2_e
    zred_uncorr = galaxies.zred_uncorr
    zred_uncorr_e = galaxies.zred_uncorr_e
    lkhd = galaxies.lkhd
    chisq = galaxies.chisq
    print('zred values loaded')

    redmapper_dtype = [('id', 'i8'),
                    ('ra', 'f8'),
                    ('dec', 'f8'),
                    ('mag', 'f4', 4),
                    ('mag_err', 'f4', 4),
                    ('sim_chisq', 'f4'),
                    ('ztrue', 'f4'),
                    ('m200', 'f4'),
                    ('central', 'i2'),
                    ('halo_id', 'i8'),
                    ('zred', 'f4'),
                    ('zred_e', 'f4'),
                    ('zred2', 'f4'),
                    ('zred2_e', 'f4'),
                    ('zred_uncorr', 'f4'),
                    ('zred_uncorr_e', 'f4'),
                    ('lkhd', 'f4'),
                    ('chisq', 'f4')]

    redmapper_array = np.zeros((len(ids),),dtype=redmapper_dtype)
    redmapper_array['id'] = ids
    redmapper_array['dec'] = dec
    redmapper_array['ra'] = ra
    redmapper_array['mag'] = mag
    redmapper_array['mag_err'] = mag_err
    redmapper_array['sim_chisq'] = sim_chisq
    redmapper_array['ztrue'] = ztrue
    redmapper_array['m200'] = m200
    redmapper_array['central'] = central
    redmapper_array['halo_id'] = halo_id
    print('original values assigned')


    redmapper_array['zred'] = zred
    redmapper_array['zred_e'] = zred_e
    redmapper_array['zred2'] = zred2
    redmapper_array['zred2_e'] = zred2_e
    redmapper_array['zred_uncorr'] = zred_uncorr
    redmapper_array['zred_uncorr_e'] = zred_uncorr_e
    redmapper_array['lkhd'] = lkhd
    redmapper_array['chisq'] = chisq
    print('zred values assigned')

    print('Saving')
    outfile = h5.File("/spiffball/kfiedler/compare_des/" + alphastr + "/photoz/" + num + ".h5", 'w') #open file called test_config.hdf5 in write mode (i.e. 'w')
    outfile.create_dataset("particles", (len(ids),), dtype = redmapper_dtype, data = redmapper_array, chunks=True, compression = "gzip") #create a new dataset called dset of given size and shape and fill it with out_array
    outfile.flush()
    t3 = time()
    print("Total Runtime: " + str(t3-t0))

run_file(num)
