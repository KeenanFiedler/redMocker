#include <stdio.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <gsl/gsl_rng.h>
#include <gsl/gsl_randist.h>
#include <gsl/gsl_sf.h>
#include <gsl/gsl_blas.h>
#include <gsl/gsl_linalg.h>
#include <gsl/gsl_cdf.h>
#include <time.h>

#include "hdf5.h"
#include "hdf5_hl.h"

typedef struct halo
{
  double mass;
  double X;
  double Y;
  double Z;
  double R;
  double redshift;
  double env_percentile;
} hostDMH;

typedef struct HODgal
{
  double X;
  double Y;
  double Z;
  double M_Z;
  double M_I;
  double M_R;
  double M_G;
  double sim_chisq;
  double redshift;
  int haloid;
  double host_mass;
  int cen_flag;
  int id;
} galaxy;

typedef struct _halo_metadata
{
  double mass;
  double density;
  double percentile;
} halo_metadata;

void populate_hod(double L_amp, double sigma_L, double logM0, double logM1,
                  double alpha, double Acon, unsigned long int seed, 
                  double corr_coeff, double sigintsq, double beta_L, double gamma_L,
                  double beta_M, double beta_alpha, char *input_fname, 
                  char *output_fname, char *env_fname);
double NFW_CDF_sampler(double * restrict CDF, gsl_rng *r);

void* read_halo_hdf5(char infile[],char dataset_name[],size_t *len);
herr_t write_gal_hdf5(char filename[], char dataset_name[], size_t len, galaxy* data);
void* read_env_hdf5(char filename[], char dataset_name[], size_t *len);
