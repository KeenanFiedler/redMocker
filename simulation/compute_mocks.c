#include "read_hdf5.h"

/**
 * @brief Program entry point: parses command-line arguments and runs the HOD
 *        galaxy mock population pipeline.
 *
 * Expects exactly 16 positional arguments (argc == 17):
 *
 *   Arg  1  L_amp       — Amplitude of the central luminosity–mass relation.
 *   Arg  2  sigma_L     — Log-normal scatter in central luminosity (dex).
 *   Arg  3  logM0       — Log₁₀ satellite cutoff mass (M☉/h).
 *   Arg  4  logM1       — Log₁₀ satellite normalisation mass at z = 0.425 (M☉/h).
 *   Arg  5  alpha       — Satellite occupation power-law slope at z = 0.425.
 *   Arg  6  A_con       — NFW concentration rescaling factor.
 *   Arg  7  seed        — Integer seed for the GSL random number generator.
 *   Arg  8  corr_coeff  — Off-diagonal correlation for the colour covariance matrix.
 *   Arg  9  sigintsq    — Intrinsic variance in log satellite count.
 *   Arg 10  beta_L      — Power-law redshift evolution exponent for L_amp.
 *   Arg 11  gamma_L     — Quadratic redshift evolution coefficient for L_amp.
 *   Arg 12  beta_M      — Power-law redshift evolution exponent for logM1.
 *   Arg 13  beta_alpha  — Linear redshift evolution coefficient for alpha.
 *   Arg 14  halo file   — Path to the input HDF5 halo catalog.
 *   Arg 15  mock file   — Path for the output HDF5 galaxy mock.
 *   Arg 16  env file    — Path to the HDF5 halo environment file.
 *
 * 
 *
 * @param argc  Number of command-line arguments (must be 17).
 * @param argv  Array of command-line argument strings.
 * @return      0 on success, -1 if the wrong number of arguments is supplied.
 */

int main(int argc, char *argv[])
{
  if(argc != 17) {
    printf("%d usage: ./compute_mocks L_amp sigma_L logM0 logM1 alpha A_con seed corr_coeff sigintsq beta_L gamma_L beta_M beta_alpha [halo catalog file] [galaxy mock file] [halo environment file]\n",argc);
    return -1;
  }
	
  double L_amp = strtod(argv[1], NULL);
  double sigma_L = strtod(argv[2], NULL);
  double logM0 = strtod(argv[3], NULL);
  double logM1 = strtod(argv[4], NULL);
  double alpha = strtod(argv[5], NULL);
  double A_con = strtod(argv[6], NULL);
  int seed = atoi(argv[7]);
  double corr_coeff = strtod(argv[8], NULL);
  double sigintsq = strtod(argv[9], NULL);
  double beta_L = strtod(argv[10], NULL);
  double gamma_L = strtod(argv[11], NULL);
  double beta_M = strtod(argv[12], NULL);
  double beta_alpha = strtod(argv[13], NULL);

  char *halo_file, *output_file, *env_file;
  size_t halo_file_ssize, output_file_ssize, env_file_ssize;

  halo_file_ssize = sizeof(char)*(strlen(argv[14]) + 1);
  output_file_ssize = sizeof(char)*(strlen(argv[15]) +1 );
  env_file_ssize = sizeof(char)*(strlen(argv[16]) +1 );

  halo_file = malloc(halo_file_ssize);
  output_file = malloc(output_file_ssize);
  env_file = malloc(env_file_ssize);
  snprintf(halo_file, halo_file_ssize, "%s", argv[14]);
  snprintf(output_file, output_file_ssize, "%s", argv[15]);
  snprintf(env_file, env_file_ssize, "%s", argv[16]);

  fprintf(stderr,"Computing HOD from %s\n", halo_file);
  fprintf(stderr,"Reading environment density from %s\n", env_file);
  fprintf(stderr,"Saving to output file %s\n", output_file);

  clock_t time;
  time = clock();

  populate_hod(L_amp, sigma_L, logM0, logM1, alpha, A_con, \
	             seed, corr_coeff, sigintsq, beta_L, gamma_L, beta_M, beta_alpha, \
               halo_file, output_file, env_file);

  time = clock() - time; 
  double time_taken = ((double)time)/CLOCKS_PER_SEC; // in seconds 
  printf("Program run in %f minutes.\n", time_taken/60);
  fflush(stdout);

  return 0;
}
