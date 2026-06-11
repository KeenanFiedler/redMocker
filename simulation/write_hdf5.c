#include "read_hdf5.h"


/**
 * @brief Writes an array of galaxy structs to a new HDF5 file as a compound
 *        dataset with separate in-memory and on-disk type definitions.
 *
 * Creates (or truncates) the specified HDF5 file and writes all galaxy data
 * to a 1-D compound dataset named dataset_name.  Two HDF5 type descriptors
 * are used:
 *   - memtype: matches the in-memory layout of the galaxy struct exactly,
 *     using native C types (H5T_NATIVE_DOUBLE, H5T_NATIVE_INT).
 *   - filetype: a packed on-disk layout where doubles and ints are stored in
 *     their native sizes but without struct padding, ensuring a compact and
 *     portable file representation.
 *
 * On-disk field order and types:
 *   x, y, z            (double) — comoving galaxy coordinates (Mpc/h)
 *   m_z, m_i, m_r, m_g (double) — absolute magnitudes (z, i, r, g bands)
 *   sim_chisq          (double) — red-sequence chi-squared
 *   redshift           (double) — galaxy redshift
 *   haloid             (int)    — host halo index
 *   host_mass          (double) — host halo virial mass (M☉/h)
 *   cen_flag           (int)    — 1 = central, 0 = satellite
 *   id                 (int)    — unique galaxy index
 *
 * @param filename      Null-terminated path for the output HDF5 file.
 *                      Any existing file at this path will be overwritten.
 * @param dataset_name  Null-terminated name for the output dataset
 *                      (e.g. "particles").
 * @param len           Number of galaxies to write.
 * @param data          Pointer to a galaxy array of length len.
 * @return              HDF5 herr_t status code from H5Dwrite(); negative on
 *                      failure.
 */
herr_t write_gal_hdf5(char filename[], char dataset_name[], size_t len, galaxy* data) {
  /* open HDF5 file*/
  hid_t memtype,filetype;
  hid_t file_id, dataset, space;
  hsize_t dims[1] = {len};
  herr_t status;

  file_id = H5Fcreate(filename, H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);

  memtype = H5Tcreate(H5T_COMPOUND, sizeof(galaxy));
  status = H5Tinsert(memtype, "x", HOFFSET(galaxy,X), H5T_NATIVE_DOUBLE);
  status = H5Tinsert(memtype, "y", HOFFSET(galaxy,Y), H5T_NATIVE_DOUBLE);
  status = H5Tinsert(memtype, "z", HOFFSET(galaxy,Z), H5T_NATIVE_DOUBLE);  
  status = H5Tinsert(memtype, "m_z", HOFFSET(galaxy,M_Z), H5T_NATIVE_DOUBLE);
  status = H5Tinsert(memtype, "m_i", HOFFSET(galaxy,M_I), H5T_NATIVE_DOUBLE);
  status = H5Tinsert(memtype, "m_r", HOFFSET(galaxy,M_R), H5T_NATIVE_DOUBLE);
  status = H5Tinsert(memtype, "m_g", HOFFSET(galaxy,M_G), H5T_NATIVE_DOUBLE);
  status = H5Tinsert(memtype, "sim_chisq", HOFFSET(galaxy,sim_chisq), H5T_NATIVE_DOUBLE);
  status = H5Tinsert(memtype, "redshift", HOFFSET(galaxy,redshift), H5T_NATIVE_DOUBLE);
  status = H5Tinsert(memtype, "haloid", HOFFSET(galaxy,haloid), H5T_NATIVE_INT);
  status = H5Tinsert(memtype, "host_mass", HOFFSET(galaxy,host_mass), H5T_NATIVE_DOUBLE);
  status = H5Tinsert(memtype, "cen_flag", HOFFSET(galaxy,cen_flag), H5T_NATIVE_INT);
  status = H5Tinsert(memtype, "id", HOFFSET(galaxy,id), H5T_NATIVE_INT);
  //H5T_IEEE_F32BE
  //H5T_STD_I32LE
  size_t float_size_on_disk = H5Tget_size(H5T_NATIVE_DOUBLE); // single precision
  size_t int_size_on_disk = H5Tget_size(H5T_NATIVE_INT);
  size_t offset = 0;
  filetype = H5Tcreate(H5T_COMPOUND, 10*float_size_on_disk+3*int_size_on_disk);
  status = H5Tinsert(filetype, "x", offset, H5T_NATIVE_DOUBLE);
  offset += float_size_on_disk;
  status = H5Tinsert(filetype, "y", offset, H5T_NATIVE_DOUBLE);
  offset += float_size_on_disk;
  status = H5Tinsert(filetype, "z", offset, H5T_NATIVE_DOUBLE);
  offset += float_size_on_disk;
  status = H5Tinsert(filetype, "m_z", offset, H5T_NATIVE_DOUBLE);
  offset += float_size_on_disk;
  status = H5Tinsert(filetype, "m_i", offset, H5T_NATIVE_DOUBLE);
  offset += float_size_on_disk;
  status = H5Tinsert(filetype, "m_r", offset, H5T_NATIVE_DOUBLE);
  offset += float_size_on_disk;
  status = H5Tinsert(filetype, "m_g", offset, H5T_NATIVE_DOUBLE);
  offset += float_size_on_disk;
  status = H5Tinsert(filetype, "sim_chisq", offset, H5T_NATIVE_DOUBLE);
  offset += float_size_on_disk;
  status = H5Tinsert(filetype, "redshift", offset, H5T_NATIVE_DOUBLE);
  offset += float_size_on_disk;
  status = H5Tinsert(filetype, "haloid", offset, H5T_NATIVE_INT);
  offset += int_size_on_disk;
  status = H5Tinsert(filetype, "host_mass", offset, H5T_NATIVE_DOUBLE);
  offset += float_size_on_disk;
  status = H5Tinsert(filetype, "cen_flag", offset, H5T_NATIVE_INT);
  offset += int_size_on_disk;
  status = H5Tinsert(filetype, "id", offset, H5T_NATIVE_INT);

  space = H5Screate_simple(1, dims, NULL);

  dataset = H5Dcreate(file_id, dataset_name, filetype, space, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
  status = H5Dwrite(dataset,memtype,H5S_ALL,H5S_ALL,H5P_DEFAULT,data);

  H5Fclose(file_id);
  return status;
}
