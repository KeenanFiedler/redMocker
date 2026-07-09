"""
get_ra_dec.py

A lightweight utility mapping script. Isolates RA, Dec and red sequence 
photo-z estimates ('zred2'), and serializes them into a compressed, 
high-speed NumPy archive for efficient usage in clustering analysis.

Command-line Arguments:
    sys.argv[1] (num)      : String or integer specifying the catalog chunk identifier.
    sys.argv[2] (alphastr) : String specifying the HOD model configuration directory.

Input Format:
    A filtered down-selected destination tracking catalog in HDF5 format:
    /spiffball/kfiedler/compare_des/<alphastr>/cut/<num>.h5

Output Format:
    A compressed NumPy tracking dictionary archive optimized for fast I/O ingestion:
    /spiffball/kfiedler/compare_des/<alphastr>/cut/<num>_ra_dec.npz
"""

import numpy as np
import h5py as h5
import sys 

num = sys.argv[1]
alphastr = sys.argv[2]
print(num)
infile = h5.File("/spiffball/kfiedler/compare_des/" + alphastr + "/cut/" + num + ".h5", 'r')
dset = infile['particles']

real_ra = dset['ra'][:]
real_dec = dset['dec'][:]
z = dset['zred2'][:]
np.savez_compressed("/spiffball/kfiedler/compare_des/" + alphastr + "/cut/" + num + '_ra_dec.npz', ra = real_ra, dec = real_dec, z = z)