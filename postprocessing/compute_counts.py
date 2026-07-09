"""
compute_counts.py

Spatial analysis script to calculate angular two-point correlation functions 
for simulated galaxy subsets. It segments galaxies into discrete redshift bins 
(0.2-0.35, 0.35-0.5, 0.5-0.65), loads a master random catalog to trace selection 
functions, and calls the Corrfunc library to compute DD (data-data) and 
DR (data-random) pair-counts.

Command-line Arguments:
    sys.argv[1] (num)      : String or integer specifying the catalog chunk identifier.
    sys.argv[2] (alphastr) : String specifying the HOD model configuration directory.

Input Format:
    - Target data coordinates from a compressed NumPy archive:
      /spiffball/kfiedler/compare_des/<alphastr>/cut/<num>_ra_dec.npz
    - A master background random catalog mapping the survey footprint geometry:
      /spiffball/kfiedler/photoz/randoms_5000.npz

Output Format:
    Saves compressed NumPy NPZ archives containing pair-count matrices for each redshift bin:
    /spiffball/kfiedler/compare_des/<alphastr>/cut/<num>_data_corr_<zmin>_<zmax>.npz
"""


import numpy as np
import sys 
from Corrfunc.mocks.DDtheta_mocks import DDtheta_mocks

num = sys.argv[1]
alphastr = sys.argv[2]
print(num)
data_vals = np.load("/spiffball/kfiedler/compare_des/" + alphastr + "/cut/" + num + '_ra_dec.npz')

ra = data_vals['ra'][:]
dec = data_vals['dec'][:]
z_red = data_vals['z'][:]

index1 = np.where((z_red > 0.2) & (z_red < 0.35))[0]
index2 = np.where((z_red > 0.35) & (z_red < 0.5))[0]
index3 = np.where((z_red > 0.5) & (z_red < 0.65))[0]

ra1 = ra[index1]
dec1 = dec[index1]

ra2 = ra[index2]
dec2 = dec[index2]

ra3 = ra[index3]
dec3 = dec[index3]

random_vals = np.load('/spiffball/kfiedler/photoz/randoms_5000.npz')
rand_RA = random_vals['ra'][:]
rand_DEC = random_vals['dec'][:]

# Setup the bins
nbins = 20
bins = np.logspace(-2, 0, nbins + 1)

# Auto pair counts in DD
autocorr=1
print('Counting DD')
DD_counts = DDtheta_mocks(autocorr, 50, bins, ra1, dec1, verbose = True)
# Cross pair counts in DR
autocorr=0
print('Counting DR')
DR_counts = DDtheta_mocks(autocorr, 50, bins, ra1, dec1, RA2=rand_RA, DEC2=rand_DEC, verbose = True)

np.savez_compressed("/spiffball/kfiedler/compare_des/" + alphastr + "/cut/" + num + '_data_corr_0.2_0.35.npz', DD_counts = DD_counts, DR_counts = DR_counts)


# Auto pair counts in DD
autocorr=1
print('Counting DD')
DD_counts = DDtheta_mocks(autocorr, 50, bins, ra2, dec2, verbose = True)
# Cross pair counts in DR
autocorr=0
print('Counting DR')
DR_counts = DDtheta_mocks(autocorr, 50, bins, ra2, dec2, RA2=rand_RA, DEC2=rand_DEC, verbose = True)

np.savez_compressed("/spiffball/kfiedler/compare_des/" + alphastr + "/cut/" + num + '_data_corr_0.35_0.5.npz', DD_counts = DD_counts, DR_counts = DR_counts)


# Auto pair counts in DD
autocorr=1
print('Counting DD')
DD_counts = DDtheta_mocks(autocorr, 50, bins, ra3, dec3, verbose = True)
# Cross pair counts in DR
autocorr=0
print('Counting DR')
DR_counts = DDtheta_mocks(autocorr, 50, bins, ra3, dec3, RA2=rand_RA, DEC2=rand_DEC, verbose = True)

np.savez_compressed("/spiffball/kfiedler/compare_des/" + alphastr + "/cut/" + num + '_data_corr_0.5_0.65.npz', DD_counts = DD_counts, DR_counts = DR_counts)