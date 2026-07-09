import math
import redmapper
import multiprocessing as mp
from time import time
import numpy as np
import h5py as h5
import healpy as hp
import os
import sys 
import Corrfunc
from Corrfunc.mocks.DDtheta_mocks import DDtheta_mocks
from Corrfunc.io import read_catalog
from Corrfunc.utils import convert_3d_counts_to_cf
import matplotlib.pyplot as plt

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
"""
indices = hp.ang2pix(1024, np.pi/2-np.radians(real_dec), np.radians(real_ra))

idx, counts = np.unique(indices, return_counts=True)
npix_1024 = hp.nside2npix(1024)
hpx_map = np.zeros(npix_1024, dtype = float)+hp.UNSEEN

hpx_map[idx] = counts
hp.mollview(hpx_map)
plt.savefig('test2.png')

random_vals = np.load('/spiffball/kfiedler/photoz/randoms.npz')
rand_RA = random_vals['ra'][:]
rand_DEC = random_vals['dec'][:]

indices = hp.ang2pix(1024, np.pi/2-np.radians(rand_DEC), np.radians(rand_RA))

idx, counts = np.unique(indices, return_counts=True)
npix_1024 = hp.nside2npix(1024)
hpx_map = np.zeros(npix_1024, dtype = float)+hp.UNSEEN

hpx_map[idx] = counts
hp.mollview(hpx_map)
plt.savefig('test_rands.png')
"""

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