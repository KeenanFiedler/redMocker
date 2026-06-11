#include "read_hdf5.h"

/**
 * @brief Reads an array of dark matter halo structs from a compound HDF5 dataset.
 *
 * Opens the specified HDF5 file and dataset, maps the following on-disk fields
 * to the hostDMH struct via an HDF5 compound type:
 *   - "M_interp"        → mass
 *   - "X_interp"        → X
 *   - "Y_interp"        → Y
 *   - "Z_interp"        → Z
 *   - "r100"            → R
 *   - "redshift_interp" → redshift
 *
 * Memory for the returned array is heap-allocated; the caller is responsible
 * for freeing it with free().  The function exits with a non-zero status and
 * prints an HDF5 error trace to stderr on any I/O failure.
 *
 * @param filename      Null-terminated path to the input HDF5 file.
 * @param dataset_name  Null-terminated name of the compound dataset to read
 *                      (e.g. "halos").
 * @param len           Output parameter; set to the number of halos read.
 * @return              Void pointer to a heap-allocated hostDMH array of
 *                      length *len.  Cast to (hostDMH *) before use.
 */
void* read_halo_hdf5(char filename[], char dataset_name[], size_t *len) {
  /* open HDF5 file*/
  hid_t halo_tid;
  hid_t file_id, dataset, space;
  hsize_t dims[2];
  file_id = H5Fopen(filename, H5F_ACC_RDONLY, H5P_DEFAULT);

  if (file_id < 0) {
    H5Eprint(H5E_DEFAULT, stderr);
    exit(1); /* by default, HDF5 lib will print error to console */
  }

  dataset = H5Dopen(file_id, dataset_name, H5P_DEFAULT);
  if (dataset < 0) {
    H5Eprint(H5E_DEFAULT, stderr);
    exit(1);
  }

  space = H5Dget_space(dataset);
  H5Sget_simple_extent_dims(space, dims, NULL);
  hostDMH *data = (hostDMH*) malloc(dims[0]*sizeof(hostDMH));

  halo_tid = H5Tcreate(H5T_COMPOUND, sizeof(hostDMH));
  H5Tinsert(halo_tid, "M_interp", HOFFSET(hostDMH,mass),H5T_NATIVE_DOUBLE);
  H5Tinsert(halo_tid, "X_interp", HOFFSET(hostDMH,X), H5T_NATIVE_DOUBLE);
  H5Tinsert(halo_tid, "Y_interp", HOFFSET(hostDMH,Y), H5T_NATIVE_DOUBLE);
  H5Tinsert(halo_tid, "Z_interp", HOFFSET(hostDMH,Z), H5T_NATIVE_DOUBLE);
  H5Tinsert(halo_tid, "r100", HOFFSET(hostDMH,R), H5T_NATIVE_DOUBLE);
  H5Tinsert(halo_tid, "redshift_interp", HOFFSET(hostDMH,redshift), H5T_NATIVE_DOUBLE);

  if (H5Dread(dataset, halo_tid, H5S_ALL, H5S_ALL, H5P_DEFAULT, data) < 0) {
    H5Eprint(H5E_DEFAULT, stderr);
    exit(1);
  }

  *len = dims[0];
  
  H5Fclose(file_id);

  return (void*)data;
}

/**
 * @brief Reads an array of halo environment metadata structs from a compound
 *        HDF5 dataset.
 *
 * Opens the specified HDF5 file and dataset, mapping the following on-disk
 * fields to the halo_metadata struct:
 *   - "mass"       → mass
 *   - "density"    → density
 *   - "percentile" → percentile
 *
 * Typically used to load local density and density-rank percentile data
 * (e.g. from a friends-of-friends or top-hat sphere measurement) that can
 * drive environment-dependent HOD extensions.  Memory for the returned array
 * is heap-allocated; the caller is responsible for freeing it with free().
 * The function exits with a non-zero status and prints an HDF5 error trace
 * to stderr on any I/O failure.
 *
 * @param filename      Null-terminated path to the input HDF5 file.
 * @param dataset_name  Null-terminated name of the compound dataset to read
 *                      (e.g. "halos").
 * @param len           Output parameter; set to the number of entries read.
 * @return              Void pointer to a heap-allocated halo_metadata array
 *                      of length *len.  Cast to (halo_metadata *) before use.
 */
void* read_env_hdf5(char filename[], char dataset_name[], size_t *len) {
  /* open HDF5 file*/
  hid_t halo_tid;
  hid_t file_id, dataset, space;
  hsize_t dims[2];

  file_id = H5Fopen(filename, H5F_ACC_RDONLY, H5P_DEFAULT);

  if (file_id < 0) {
    H5Eprint(H5E_DEFAULT, stderr);
    exit(1); /* by default, HDF5 lib will print error to console */
  }

  dataset = H5Dopen(file_id, dataset_name, H5P_DEFAULT);
  if (dataset < 0) {
    H5Eprint(H5E_DEFAULT, stderr);
    exit(1);
  }

  space = H5Dget_space(dataset);
  H5Sget_simple_extent_dims(space, dims, NULL);
  halo_metadata *data = (halo_metadata*) malloc(dims[0]*sizeof(halo_metadata));

  halo_tid = H5Tcreate(H5T_COMPOUND, sizeof(halo_metadata));
  H5Tinsert(halo_tid, "mass", HOFFSET(halo_metadata,mass),H5T_NATIVE_DOUBLE);
  H5Tinsert(halo_tid, "density", HOFFSET(halo_metadata,density),H5T_NATIVE_DOUBLE);
  H5Tinsert(halo_tid, "percentile", HOFFSET(halo_metadata,percentile),H5T_NATIVE_DOUBLE);

  if (H5Dread(dataset, halo_tid, H5S_ALL, H5S_ALL, H5P_DEFAULT, data) < 0) {
    H5Eprint(H5E_DEFAULT, stderr);
    exit(1);
  }

  *len = dims[0];

  H5Fclose(file_id);

  return (void*)data;
}
