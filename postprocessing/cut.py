"""
cut.py

Post-processing filtering module designed to parse data components 
from calculated photometric redshift (photo-z) catalog files. Cuts the files to 
remove galaxies with L < 0.5L* and chisq > 8

Command-line Arguments:
    sys.argv[1] (num)      : String or integer specifying the catalog chunk identifier.
    sys.argv[2] (alphastr) : String specifying the HOD model configuration directory.

Input Format:
    An evaluation file containing computed redMaPPer photo-z catalog metrics:
    /spiffball/kfiedler/compare_des/<alphastr>/photoz/<num>.h5

Output Format:
    (Saves filtered subsets using identical structural schema layouts based on 
    active pruning criteria for analysis).
"""

import numpy as np
import h5py as h5
import math
import sys


num = sys.argv[1]
alphastr = sys.argv[2]
print(num)
infile = h5.File("/spiffball/kfiedler/compare_des/" + alphastr + "/photoz/" + num + ".h5", 'r')
dset = infile['particles']

mag = dset['mag'][:]
mag_z = mag[:,3]
mag_i = mag[:,2]
mag_r = mag[:,1]
mag_g = mag[:,0]
print("Sim : " + num + "\nGals: " + str(len(mag_z)))
mag_err = dset['mag_err'][:]
mag_err_z = mag_err[:,3]
mag_err_i = mag_err[:,2]
mag_err_r = mag_err[:,1]
mag_err_g = mag_err[:,0]

sim_chisq = dset['sim_chisq'][:]
m200 = dset['m200'][:]
ids = dset['id'][:]
ztrue = dset['ztrue'][:]
central = dset['central'][:]
halo_id = dset['halo_id'][:]
ra = dset['ra'][:]
dec = dset['dec'][:]

zred = dset['zred'][:]
zred_e = dset['zred_e'][:]
zred2 = dset['zred2'][:]
zred2_e = dset['zred2_e'][:]
zred_uncorr = dset['zred_uncorr_e'][:]
zred_uncorr_e = dset['zred_uncorr_e'][:]
lkhd = dset['lkhd'][:]
chisq = dset['chisq'][:]

print("My number before cuts: " + str(len(mag_z)))

# calculating 0.2L* for each gal
Z = [0.009999999776,0.01999999955,0.02999999933,0.03999999911,0.05000000075,0.05999999866,0.0700000003,0.07999999821,0.09000000358,0.1000000015,0.1099999994,0.1199999973,0.1299999952,0.1400000006,0.150000006,0.1599999964,0.1700000018,0.1800000072,0.1899999976,0.200000003,0.2099999934,0.2199999988,0.2300000042,0.2399999946,0.25,0.2599999905,0.2700000107,0.2800000012,0.2899999917,0.3000000119,0.3100000024,0.3199999928,0.3300000131,0.3400000036,0.349999994,0.3600000143,0.3700000048,0.3799999952,0.3899999857,0.400000006,0.4099999964,0.4199999869,0.4300000072,0.4399999976,0.4499999881,0.4600000083,0.4699999988,0.4799999893,0.4900000095,0.5,0.5099999905,0.5199999809,0.5299999714,0.5400000215,0.5500000119,0.5600000024,0.5699999928,0.5799999833,0.5899999738,0.6000000238,0.6100000143,0.6200000048,0.6299999952,0.6399999857,0.6499999762,0.6600000262,0.6700000167,0.6800000072,0.6899999976,0.6999999881,0.7099999785,0.7200000286,0.7300000191,0.7400000095,0.75,0.7599999905,0.7699999809,0.7799999714,0.7900000215,0.8000000119,0.8100000024,0.8199999928,0.8299999833,0.8399999738,0.8500000238,0.8600000143,0.8700000048,0.8799999952,0.8899999857,0.8999999762,0.9100000262,0.9200000167,0.9300000072,0.9399999976,0.9499999881,0.9599999785,0.9700000286,0.9800000191,0.9900000095,1,1.00999999,1.019999981,1.029999971,1.039999962,1.049999952,1.059999943,1.070000052,1.080000043,1.090000033,1.100000024,1.110000014,1.120000005,1.129999995,1.139999986,1.149999976,1.159999967,1.169999957,1.179999948,1.190000057,1.200000048]
MSTAR = [10.74893188,12.26454353,13.15995789,13.79329395,14.29211903,14.70176792,15.04958057,15.349123,15.61429691,15.85298443,16.06766319,16.2641201,16.4444046,16.61076355,16.76582718,16.91499138,17.05547333,17.19031525,17.32033348,17.44415474,17.56077385,17.67229652,17.78026199,17.88505554,17.98591423,18.08111954,18.17295456,18.26151466,18.34700966,18.42977333,18.50851822,18.58485985,18.66194344,18.73989868,18.81583977,18.8852005,18.95275497,19.0163765,19.07614899,19.1343708,19.1919384,19.24809647,19.30387688,19.35934067,19.4135685,19.46509361,19.51548195,19.56291771,19.60744286,19.65095901,19.6991272,19.74635887,19.79482269,19.84455109,19.89343834,19.93554878,19.97687531,20.01772118,20.05811501,20.09779549,20.1412487,20.18403053,20.2271328,20.27057076,20.31339836,20.35269928,20.39142036,20.43110847,20.47177696,20.51191521,20.5451355,20.57785225,20.61164474,20.64652634,20.68094063,20.70974159,20.73809624,20.76736832,20.79756927,20.82735634,20.85534096,20.88293266,20.91123199,20.94024658,20.96889305,20.99609947,21.02295303,21.04999161,21.07722282,21.10412407,21.12766457,21.15089035,21.17548561,21.20145988,21.2271347,21.25581169,21.28420258,21.31210709,21.33952713,21.36667633,21.39376831,21.42060089,21.44761848,21.47482681,21.501791,21.52859688,21.55516624,21.58294296,21.61193466,21.64070129,21.65855598,21.67619324,21.69984818,21.7295208,21.75898933,21.78965378,21.82011986,21.84850121,21.87480164,21.90090942]

index = np.where(mag_z < np.interp(zred2,Z,MSTAR)-2.5*math.log10(0.5))[0]
m200 = m200[index]
ztrue = ztrue[index]
mag_z = mag_z[index]
mag_i = mag_i[index]
mag_r = mag_r[index]
mag_g = mag_g[index]
mag_err_z = mag_err_z[index]
mag_err_i = mag_err_i[index]
mag_err_r = mag_err_r[index]
mag_err_g = mag_err_g[index]
sim_chisq = sim_chisq[index]
ids = ids[index]
central = central[index]
halo_id = halo_id[index]
ra = ra[index]
dec = dec[index]
zred = zred[index]
zred_e = zred_e[index]
zred2 = zred2[index]
zred2_e = zred2_e[index]
zred_uncorr = zred_uncorr[index]
zred_uncorr_e = zred_uncorr_e[index]
lkhd = lkhd[index]
chisq = chisq[index]


print("My number after 0.2L*: " + str(len(mag_z)))
index = np.where(chisq < 8)[0]

m200 = m200[index]
ztrue = ztrue[index]
mag_z = mag_z[index]
mag_i = mag_i[index]
mag_r = mag_r[index]
mag_g = mag_g[index]
mag_err_z = mag_err_z[index]
mag_err_i = mag_err_i[index]
mag_err_r = mag_err_r[index]
mag_err_g = mag_err_g[index]
sim_chisq = sim_chisq[index]
ids = ids[index]
central = central[index]
halo_id = halo_id[index]
ra = ra[index]
dec = dec[index]
zred = zred[index]
zred_e = zred_e[index]
zred2 = zred2[index]
zred2_e = zred2_e[index]
zred_uncorr = zred_uncorr[index]
zred_uncorr_e = zred_uncorr_e[index]
lkhd = lkhd[index]
chisq = chisq[index]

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
                   ('z_chisq', 'f4'),
                   ('chisq', 'f4')]


print("My number after chisq: " + str(len(mag_z)))

mag = mag_g.reshape(len(mag_g),1) 
mag = np.append(mag, mag_r.reshape(len(mag_r),1) , 1)
mag = np.append(mag, mag_i.reshape(len(mag_i),1) , 1)
mag = np.append(mag, mag_z.reshape(len(mag_z),1) , 1)

mag_err = mag_err_g.reshape(len(mag_err_g),1) 
mag_err = np.append(mag_err, mag_err_r.reshape(len(mag_err_r),1) , 1)
mag_err = np.append(mag_err, mag_err_i.reshape(len(mag_err_i),1) , 1)
mag_err = np.append(mag_err, mag_err_z.reshape(len(mag_err_z),1) , 1)

redmapper_array = np.zeros((len(chisq),),dtype=redmapper_dtype)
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


redmapper_array['zred'] = zred
redmapper_array['zred_e'] = zred_e
redmapper_array['zred2'] = zred2
redmapper_array['zred2_e'] = zred2_e
redmapper_array['zred_uncorr'] = zred_uncorr
redmapper_array['zred_uncorr_e'] = zred_uncorr_e
redmapper_array['lkhd'] = lkhd
redmapper_array['chisq'] = chisq

infile.close()

outfile = h5.File("/spiffball/kfiedler/compare_des/" + alphastr + "/cut/" + num + ".h5", 'w') #open file called test_config.hdf5 in write mode (i.e. 'w')
outfile.create_dataset("particles", (len(chisq),), dtype = redmapper_dtype, data = redmapper_array, chunks=True, compression = "gzip") #create a new dataset called dset of given size and shape and fill it with out_array
outfile.flush()

