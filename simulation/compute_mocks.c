#include "read_hdf5.h"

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
