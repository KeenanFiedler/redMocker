"""
afterburners.py

Post-processing pipeline script to add observational realism to mock galaxy catalogs.
This script reads the raw HOD simulation outputs, applies spatial translation, 
converts comoving Cartesian coordinates into celestial coordinates (RA/Dec), and 
simulates realistic Dark Energy Survey (DES) depth-dependent photometric observations 
and errors using HealSparse depth maps.

Command-line Arguments:
    sys.argv[1] (num)      : String or integer specifying the catalog chunk identifier.
    sys.argv[2] (alphastr) : String specifying the HOD model configuration or parameter directory.

Input Format:
    An HDF5 file containing raw HOD galaxies with true magnitudes at:
    /spiffball/kfiedler/compare_des/<alphastr>/initial_sims/output_des_1000_<num>.h5

Output Format:
    An HDF5 file containing coordinates, true and observed g,r,i,z magnitudes, and 
    associated observational uncertainties compressed using gzip at:
    /spiffball/kfiedler/compare_des/<alphastr>/final_catalogs/<num>.h5
"""
import h5py as h5
import numpy as np
import healsparse as hs
import healpy as hp
import sys

num = sys.argv[1]
alphastr = sys.argv[2]
print(num)
infile = h5.File('/spiffball/kfiedler/compare_des/' + alphastr + '/initial_sims/output_des_1000_' + num + '.h5', 'r')
dset = infile['particles']
m_z = dset['m_z'][:]
m_i = dset['m_i'][:]
m_r = dset['m_r'][:]
m_g = dset['m_g'][:]
print(max(m_z))
print(max(m_i))
print(max(m_r))
print(max(m_g))
x = dset['x'][:]
y = dset['y'][:]
z = dset['z'][:]
sim_chisq = dset['sim_chisq'][:]
redshift = dset['redshift'][:]
haloid = dset['haloid'][:]
host_mass = dset['host_mass'][:]
cen_flag = dset['cen_flag'][:]
ids = dset['id'][:]

print(len(m_z))
index = np.where((m_z > 5))[0]

m_z = m_z[index]
print(len(m_z))
m_i = m_i[index]
m_r = m_r[index]
m_g = m_g[index]
sim_chisq = sim_chisq[index]
redshift = redshift[index]
host_mass = host_mass[index]
x = x[index]
y = y[index]
z = z[index]
haloid = haloid[index]
cen_flag = cen_flag[index]
ids = ids[index]


##################################
###CONVERTING TO RA/DEC###########
##################################
x = x+990
y = y+990
z = z+990
pos = np.append(x.reshape(len(x),1), y.reshape(len(y),1), 1)
pos = np.append(pos, z.reshape(len(z),1),1) 
theta, phi = hp.vec2ang(pos)
ra = np.rad2deg(phi)
dec = np.rad2deg(0.5 * np.pi - theta)

############################
#########ADD ERROR#########
############################
#Here we let the zero-point mag be the value of DES. 
m_zp = 30.
mags = [m_g,m_r,m_i,m_z]
length = len(m_g)

out_dtype = [('id', 'i8'),
             ('x', '>f8'), 
             ('y', '>f8'), 
             ('z', '>f8'), 
             ('ra', '>f8'),
             ('dec', '>f8'),
             ('m_z_true', '>f8'), 
             ('m_i_true', '>f8'), 
             ('m_r_true', '>f8'), 
             ('m_g_true', '>f8'),
             ('m_z_obs', '>f8'), 
             ('m_i_obs', '>f8'), 
             ('m_r_obs', '>f8'), 
             ('m_g_obs', '>f8'), 
             ('m_z_err', '>f8'), 
             ('m_i_err', '>f8'), 
             ('m_r_err', '>f8'), 
             ('m_g_err', '>f8'), 
             ('sim_chisq', '>f8'),
             ('redshift', '>f8'),
             ('haloid', 'i8'),
             ('host_mass', '>f8'),
             ('cen_flag', 'i2')]
out_array = np.zeros((length,), dtype = out_dtype)

#Just the names of the bands.
rmbands = ['g', 'r', 'i', 'z']
b = np.array([3.27e-12, 4.83e-12, 6.00e-12, 9.00e-12])
F_o = 10.**(0.4*m_zp)

for i, band in enumerate(rmbands):
    #We bring the limiting magnitudes, the exposure time, the true magnitudes, and the observed magnitudes for each band.
    #We also evaluate in the pix_array to obtain the associated limmags and associated exposure times.
    m_lim = hs.HealSparseMap.read(f'/spiffball/kfiedler/sim_afterburns/y6a1_gold_1.1-10{band}_sof_depthstr.hs')['limmag'][:]
    t_eff = hs.HealSparseMap.read(f'/spiffball/kfiedler/sim_afterburns/y6a1_gold_1.1-10{band}_sof_depthstr.hs')['exptime'][:]
    m_t = mags[i]
    #Provided that there can be bad data, we select only the values that are positive:
    use = (10.<m_lim)*(m_lim<40.)*(0.<t_eff)*(t_eff<10.)

    m_lim = np.mean(m_lim[use])
    t_eff = np.mean(t_eff[use])
    #We also replace the true magnitudes by the dusty magnitudes
    out_array[f'm_{band}_true'] = m_t
    #We compute the errors with the 'true magnitudes' that now have dust.
    F_obs = (np.random.poisson((10.**(-0.4*(m_t-m_zp)))*t_eff+(((10.**(-0.8*(m_lim-m_zp)))*t_eff)/100.) 
                                      - 10.**(-0.4*(m_lim-m_zp)))-(((10.**(-0.8*(m_lim-m_zp)))*t_eff)/100.) 
                                      + 10.**(-0.4*(m_lim-m_zp)))/t_eff
    sigma_flux = np.sqrt((10.**(-0.4*(m_t-m_zp)))*t_eff+(((10.**(-0.8*(m_lim-m_zp)))*t_eff)/100.) 
                                - 10.**(-0.4*(m_lim-m_zp)))/t_eff
    #we only replace the values of the observed magnitudes in which we were able to work. Otherwise, we keep them as they were.
    m_obs = (-2.5/np.log(10.))*(np.log(b[i])+np.arcsinh(F_obs/(2.*b[i]*F_o)))
    sigma_obs = (2.5/np.log(10.))*(sigma_flux/np.sqrt(F_obs**2.+(2*b[i]*F_o)**2.))
    out_array[f'm_{band}_obs'] = m_obs
    out_array[f'm_{band}_err'] = sigma_obs

out_array['x'] = x
out_array['y'] = y
out_array['z'] = z
out_array['ra'] = ra
out_array['dec'] = dec
out_array['sim_chisq'] = sim_chisq
out_array['redshift'] = redshift
out_array['haloid'] = haloid
out_array['host_mass'] = host_mass
out_array['cen_flag'] = cen_flag
out_array['id'] = ids

outfile = h5.File("/spiffball/kfiedler/compare_des/" + alphastr + "/final_catalogs/" + num + ".h5", 'w') #open file called test_config.hdf5 in write mode (i.e. 'w')
outfile.create_dataset("particles", (length,), dtype = out_dtype, data = out_array, chunks=True, compression = "gzip") #create a new dataset called dset of given size and shape and fill it with out_array
outfile.flush()