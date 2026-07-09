import math
import redmapper
import multiprocessing as mp
from time import time
import numpy as np
import h5py as h5
import os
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