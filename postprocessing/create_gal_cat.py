"""
create_gal_cat.py

Data reformatting module to build standardized redMaPPer galaxy calibration catalogs. 
This script translates properties from the post-processed observed HDF5 simulations 
into a highly structured internal representation required by redMaPPer cluster verification 
pipelines, appending metadata header matrices (limiting magnitudes, reference band indices, etc.).

Command-line Arguments:
    sys.argv[1] (num)      : String or integer specifying the catalog chunk identifier.
    sys.argv[2] (alphastr) : String specifying the HOD model configuration directory.

Input Format:
    A post-processed simulated observed galaxy catalog in HDF5 format:
    /spiffball/kfiedler/compare_des/<alphastr>/final_catalogs/<num>.h5

Output Format:
    Writes structured redMaPPer sub-catalogs formatted into targeted binary calibration streams:
    /spiffball/kfiedler/compare_des/<alphastr>/runs/<num>/galparent/calib
"""

import redmapper
import numpy as np
import h5py as h5
import sys


num = sys.argv[1]
alphastr = sys.argv[2] 

filename = "/spiffball/kfiedler/compare_des/" + alphastr + "/runs/" + num + "/galparent/calib"

#bring in catalog
infile = h5.File("/spiffball/kfiedler/compare_des/" + alphastr + "/final_catalogs/" + num + ".h5", 'r')
#print("Keys: %s" % infile.keys())
#get the correct data
dset = infile['particles']
#print(dset.keys())
ids = dset['id'][:]
ra = dset['ra'][:]
dec = dset['dec'][:]
refmag = dset['m_z_obs'][:]
refmag_err = dset['m_z_err'][:]

mag_z = dset['m_z_obs'][:]
mag_err_z = dset['m_z_err'][:]
mag_i = dset['m_i_obs'][:]
mag_err_i = dset['m_i_err'][:]
mag_r = dset['m_r_obs'][:]
mag_err_r = dset['m_r_err'][:]
mag_g = dset['m_g_obs'][:]
mag_err_g = dset['m_g_err'][:]

ebv = np.zeros(len(mag_z))
ztrue = dset['redshift'][:]
m200 = dset['host_mass'][:]
central = dset['cen_flag'][:]
halo_id = dset['haloid'][:]

mag = mag_g.reshape(len(mag_g),1) 
mag = np.append(mag, mag_r.reshape(len(mag_r),1) , 1)
mag = np.append(mag, mag_i.reshape(len(mag_i),1) , 1)
mag = np.append(mag, mag_z.reshape(len(mag_z),1) , 1)

mag_err = mag_err_g.reshape(len(mag_err_g),1) 
mag_err = np.append(mag_err, mag_err_r.reshape(len(mag_err_r),1) , 1)
mag_err = np.append(mag_err, mag_err_i.reshape(len(mag_err_i),1) , 1)
mag_err = np.append(mag_err, mag_err_z.reshape(len(mag_err_z),1) , 1)


# make new h5 dataset using cuts - flags_gold = central gal; refmag = z; 
redmapper_dtype = [('id', 'i8'),
                    ('ra', 'f8'),
                    ('dec', 'f8'),
                    ('refmag', 'f4'),
                    ('refmag_err', 'f4'),
                    ('mag', 'f4', 4),
                    ('mag_err', 'f4', 4),
                    ('ebv', 'f4'),
                    ('ztrue', 'f4'),
                    ('m200', 'f4'),
                    ('central', 'i2'),
                    ('halo_id', 'i8')]
# get new ndarray with proper format and values

redmapper_array = np.zeros((len(ids),),dtype=redmapper_dtype)
redmapper_array['id'] = ids
redmapper_array['dec'] = dec
redmapper_array['ra'] = ra
redmapper_array['refmag'] = refmag
redmapper_array['refmag_err'] = refmag_err
redmapper_array['mag'] = mag
redmapper_array['mag_err'] = mag_err
redmapper_array['ebv'] = ebv
redmapper_array['ztrue'] = ztrue
redmapper_array['m200'] = m200
redmapper_array['central'] = central
redmapper_array['halo_id'] = halo_id

print("New Data Array Created!")
print(len(ids))

#info_dict for redmapper
info_dict = {}
info_dict['LIM_REF'] = 22.4 #limiting_mag_reference_band 
info_dict['REF_IND'] = 3 #index_for_reference_band
info_dict['AREA'] = 5158 #catalog_area
info_dict['NMAG'] = 4
info_dict['MODE'] = 'DES' #file_mode # currently SDSS, DES, or LSST
info_dict['ZP'] = 30 #reference_zeropoint_for_mag_to_flux
info_dict['B'] = np.array([3.27e-12, 4.83e-12, 6.00e-12, 9.00e-12])
info_dict['G_IND'] = 0  # g-band index
info_dict['R_IND'] = 1 # r-band index
info_dict['I_IND'] = 2 # i-band index
info_dict['Z_IND'] = 3 # z-band index

#append to galaxies
print("Begin Catalog Creation!")
# use ingest_truth = True to get simulated
maker = redmapper.GalaxyCatalogMaker(filename, info_dict, ingest_truth = True)
maker.append_galaxies(redmapper_array)
print("Galaxies Appended!")
maker.finalize_catalog()
print("Catalog Finalized!")
infile.close()
