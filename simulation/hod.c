#include "read_hdf5.h"

#define Mpc_to_cm 3.0856e24 /*Conversion factor from Mpc to cm */
#define Msun_to_g 1.989e33 /*Conversion factor from Msun to grams*/
#define G 6.672e-8 /*Universal Gravitational Constant in cgs units*/
#define Hubble 3.2407789e-18 /*Hubble's constant h/sec*/
#define M_MAX 27.16   /* maximum magnitude cutoff */
#define ZMIN 0.1
#define ZMAX 0.8
#define DZ   0.001
#define NZ   ((int)((ZMAX - ZMIN)/DZ) + 1)
#define rho_crit (3.0*pow(Hubble, 2.0) / (8.0 * M_PI * G)) * (pow(Mpc_to_cm, 3.0) / Msun_to_g) /*Cosmological Critical Density in Msun h^2 / Mpc^3 */
#define INDEX11(i,j) (i*11 + j)

double Z[120] = {0.01,0.02,0.03,0.04,0.05,0.06,0.07,0.08,0.09,0.1,0.11,0.12,0.13,0.14,0.15,0.16,0.17,0.18,0.19,0.2,0.21,0.22,0.23,0.24,0.25,0.26,0.27,0.28,0.29,0.3,0.31,0.32,0.33,0.34,0.35,0.36,0.37,0.38,0.39,0.4,0.41,0.42,0.43,0.44,0.45,0.46,0.47,0.48,0.49,0.5,0.51,0.52,0.53,0.54,0.55,0.56,0.57,0.58,0.59,0.6,0.61,0.62,0.63,0.64,0.65,0.66,0.67,0.68,0.69,0.7,0.71,0.72,0.73,0.74,0.75,0.76,0.77,0.78,0.79,0.8,0.81,0.82,0.83,0.84,0.85,0.86,0.87,0.88,0.89,0.9,0.91,0.92,0.93,0.94,0.95,0.96,0.97,0.98,0.99,1,1.01,1.02,1.03,1.04,1.05,1.06,1.07,1.08,1.09,1.1,1.11,1.12,1.13,1.14,1.15,1.16,1.17,1.18,1.19,1.2};
double MSTAR[120] = {10.748932,12.264544,13.159958,13.793294,14.292119,14.701768,15.049581,15.349123,15.614297,15.852984,16.067663,16.26412,16.444405,16.610764,16.765827,16.914991,17.055473,17.190315,17.320333,17.444155,17.560774,17.672297,17.780262,17.885056,17.985914,18.08112,18.172955,18.261515,18.34701,18.429773,18.508518,18.58486,18.661943,18.739899,18.81584,18.8852,18.952755,19.016376,19.076149,19.13437,19.191938,19.248096,19.303877,19.35934,19.413568,19.465094,19.515482,19.562918,19.607443,19.650959,19.699127,19.746359,19.794823,19.844551,19.893438,19.935549,19.976875,20.017721,20.058115,20.097795,20.141249,20.18403,20.227133,20.27057,20.313398,20.3527,20.39142,20.431108,20.471777,20.511915,20.545135,20.577852,20.611645,20.646526,20.68094,20.709742,20.738096,20.767368,20.79757,20.827356,20.855341,20.882933,20.911232,20.940247,20.968893,20.9961,21.022953,21.049992,21.077223,21.104124,21.127665,21.15089,21.175486,21.20146,21.227135,21.255812,21.284203,21.312107,21.339527,21.366676,21.393768,21.4206,21.447618,21.474827,21.501791,21.528597,21.555166,21.582943,21.611935,21.640701,21.658556,21.676193,21.699848,21.72952,21.75899,21.789654,21.82012,21.848501,21.874802,21.90091};

typedef struct {
    int Nbins;
    double *M_vals;
    double *PDF;
    double *CDF;
    double norm;  // integral over range
} SchechterDist;

typedef struct {
    SchechterDist *full;   // full distribution
    SchechterDist *bright; // M < M_split
    SchechterDist *faint;  // M > M_split
} SchechterSplit;

SchechterSplit *schechter_table[NZ];

/* These functions populate halos with HOD galaxies from an HDF5 halo catalog */
/* The outputs specify galaxy positions, and velocities (host mass and satellite/central identification have been dropped for speed and space considerations) */
//Interpolates m_star_z given a redshift
double get_mstar(double redshift){
  double m_star_z = 0;
  for(int i = 0; i < 120; i++){
    if (Z[i]>redshift){
      double z1 = Z[i-1];
      double z2 = Z[i];
      double m1 = MSTAR[i-1];
      double m2 = MSTAR[i];
      m_star_z = m1 + ((m2-m1)/(z2-z1))*(redshift-z1);
      break;
    }
  }
  return m_star_z;
}

SchechterDist *build_schechter_range(double m_star_z,
                                     double M_lo, double M_hi, int Nbins) {
    SchechterDist *dist = malloc(sizeof(SchechterDist));
    dist->Nbins = Nbins;
    dist->M_vals = malloc(Nbins * sizeof(double));
    dist->PDF    = malloc(Nbins * sizeof(double));
    dist->CDF    = malloc(Nbins * sizeof(double));

    double dM = (M_hi - M_lo) / (Nbins - 1);
    double norm = 0.0;
    double alpha = -1.0;

    for (int i=0; i<Nbins; i++) {
        double M = M_lo + i*dM;
        double x = powf(10.0f, 0.4f * (m_star_z - M));
        double phi = 0.4f*log(10.0f) * powf(x, alpha+1) * expf(-x);
        dist->M_vals[i] = M;
        dist->PDF[i] = phi;
        norm += phi;
    }

    // normalize & build CDF
    double cumulative = 0.0;
    for (int i=0; i<Nbins; i++) {
        dist->PDF[i] /= norm;
        cumulative   += dist->PDF[i];
        dist->CDF[i]  = cumulative;
    }
    dist->norm = norm;
    return dist;
}

SchechterSplit *build_schechter_split(double redshift, int Nbins) {
    double m_star_z = get_mstar(redshift);
    double M_split  = m_star_z - 2.5f*log10(0.2f); // mag at 0.2 L*
    double M_min    = m_star_z - 4.0f;             // bright end

    SchechterSplit *ss = malloc(sizeof(SchechterSplit));

    ss->full   = build_schechter_range(m_star_z, M_min, M_MAX,   Nbins);
    ss->bright = build_schechter_range(m_star_z, M_min, M_split, Nbins);
    ss->faint  = build_schechter_range(m_star_z, M_split, M_MAX, Nbins);

    return ss;
}

void free_schechter_distribution(SchechterDist *dist) {
    if (!dist) return;
    free(dist->M_vals);
    free(dist->PDF);
    free(dist->CDF);
    free(dist);
}

void free_schechter_split(SchechterSplit *ss) {
    if (!ss) return;
    free_schechter_distribution(ss->full);
    free_schechter_distribution(ss->bright);
    free_schechter_distribution(ss->faint);
    free(ss);
}

void init_schechter_table(int Nbins) {
    for (int i = 0; i < NZ; i++) {
        double z = ZMIN + i * DZ;
        schechter_table[i] = build_schechter_split(z, Nbins);
    }
}

SchechterSplit *get_schechter_for_z(double z) {
    if (z < ZMIN) z = ZMIN;
    if (z > ZMAX) z = ZMAX;
    int idx = (int)round((z - ZMIN)/DZ);
    if (idx < 0) idx = 0;
    if (idx >= NZ) idx = NZ-1;
    return schechter_table[idx];
}

double compute_chisq(double m_g, double m_r, double m_i, double m_z, double redshift, double corr_coeff) {
    // Precalculate the expected value for chisq computation
    double m_star_z = get_mstar(redshift);

    // Calibration arrays
    double reds[15] = {0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5, 0.55, 0.6, 0.65, 0.7, 0.75, 0.8};
    double pivotsi[15] = {0.26434153,0.2978169,0.30353874,0.29578754,0.30042472,0.30419052,0.32863367,0.3527294,0.38009438,0.4007762,0.4249712,0.4452675,0.45719853,0.4888765,0.5144802};
    double slopesi[15] = {-0.00976994,-0.00838406,-0.00699819,-0.00577208,-0.00454596,-0.00419332,-0.00384067,-0.00367237,-0.00350406,-0.00359702,-0.00368999,-0.00355424,-0.00341849,-0.00462805,-0.0058376};
    double sigmasi[15] = {0.01615826,0.01565153,0.0151448,0.01463806,0.01568824,0.01673841,0.01778858,0.01902652,0.02026447,0.02150242,0.02357815,0.02565387,0.0277296,0.03111006,0.03449051};
    double pivotsr[15] = {0.3985091,0.39426523,0.41740182,0.45329344,0.4943152,0.5390563,0.5685998,0.618184,0.7057534,0.81192684,0.9290929,1.0187784,1.0947056,1.1628588,1.2442836};
    double slopesr[15] = {-0.01245584,-0.00958611,-0.00671639,-0.00677718,-0.00683798,-0.00774615,-0.00865432,-0.01038886,-0.01212339,-0.01342802,-0.01473265,-0.01773969,-0.02074674,-0.02419447,-0.0276422};
    double sigmasr[15] = {0.01810592,0.01736062,0.01661532,0.01587003,0.01729055,0.01871106,0.02013158,0.02331199,0.02649241,0.02967282,0.03450201,0.03933118,0.04416036,0.05039145,0.05662253};
    double pivotsg[15] = {0.9110348,1.0481297,1.198507,1.3514793,1.4782226,1.6062269,1.7009772,1.7321857,1.7564543,1.7555407,1.7490166,1.7627976,1.7711396,1.7266693,1.6620319};
    double slopesg[15] = {-0.020915,-0.02128445,-0.02165389,-0.02400364,-0.02635339,-0.02973466,-0.03311593,-0.03390401,-0.03469209,-0.03307269,-0.03145328,-0.04122003,-0.0509868,-0.08617612,-0.12136545};
    double sigmasg[15] = {0.02685739,0.02810269,0.02934798,0.03059327,0.03627098,0.04194869,0.0476264,0.05308582,0.05854523,0.06400465,0.08127777,0.09855086,0.11582398,0.15355713,0.19129027};

    // Interpolate calibration parameters for the given redshift
    double pivoti=0, slopei=0, sigmai=0;
    double pivotr=0, sloper=0, sigmar=0;
    double pivotg=0, slopeg=0, sigmag=0;

    const int N = sizeof(reds) / sizeof(reds[0]);
    // Handle below minimum redshift
    if (redshift <= reds[0]) {
      pivoti = pivotsi[0]; slopei = slopesi[0]; sigmai = sigmasi[0];
      pivotr = pivotsr[0]; sloper = slopesr[0]; sigmar = sigmasr[0];
      pivotg = pivotsg[0]; slopeg = slopesg[0]; sigmag = sigmasg[0];
    } else if (redshift >= reds[N-1]) {
      // Handle above maximum redshift
      pivoti = pivotsi[N-1]; slopei = slopesi[N-1]; sigmai = sigmasi[N-1];
      pivotr = pivotsr[N-1]; sloper = slopesr[N-1]; sigmar = sigmasr[N-1];
      pivotg = pivotsg[N-1]; slopeg = slopesg[N-1]; sigmag = sigmasg[N-1];
    } else {
      for (int i = 1; i < N; i++) {
        if (redshift < reds[i]) {
          double z1 = reds[i - 1], z2 = reds[i], f = (redshift - z1) / (z2 - z1);
          pivoti = pivotsi[i - 1] + f * (pivotsi[i] - pivotsi[i - 1]);
          slopei = slopesi[i - 1] + f * (slopesi[i] - slopesi[i - 1]);
          sigmai = sigmasi[i - 1] + f * (sigmasi[i] - sigmasi[i - 1]);
          pivotr = pivotsr[i - 1] + f * (pivotsr[i] - pivotsr[i - 1]);
          sloper = slopesr[i - 1] + f * (slopesr[i] - slopesr[i - 1]);
          sigmar = sigmasr[i - 1] + f * (sigmasr[i] - sigmasr[i - 1]);
          pivotg = pivotsg[i - 1] + f * (pivotsg[i] - pivotsg[i - 1]);
          slopeg = slopesg[i - 1] + f * (slopesg[i] - slopesg[i - 1]);
          sigmag = sigmasg[i - 1] + f * (sigmasg[i] - sigmasg[i - 1]);
          break;
        }
      }
    }

    // Covariance matrix from redmapper calibration
    double covmat[9] = {
        sigmag*sigmag,          corr_coeff*sigmag*sigmar, corr_coeff*sigmag*sigmai,
        corr_coeff*sigmag*sigmar, sigmar*sigmar,          corr_coeff*sigmar*sigmai,
        corr_coeff*sigmag*sigmai, corr_coeff*sigmar*sigmai, sigmai*sigmai
    };

    gsl_matrix_const_view mat = gsl_matrix_const_view_array(covmat, 3, 3);
    gsl_matrix *cov_copy = gsl_matrix_alloc(3, 3);
    gsl_matrix_memcpy(cov_copy, &mat.matrix);

    gsl_permutation *perm = gsl_permutation_alloc(3);
    int signum;
    gsl_linalg_LU_decomp(cov_copy, perm, &signum);

    gsl_matrix *cov_inv = gsl_matrix_alloc(3, 3);
    gsl_linalg_LU_invert(cov_copy, perm, cov_inv);

    // Mean color model
    double dm = m_z - m_star_z;
    gsl_vector *mu = gsl_vector_alloc(3);
    gsl_vector_set(mu, 0, pivotg + slopeg * dm);
    gsl_vector_set(mu, 1, pivotr + sloper * dm);
    gsl_vector_set(mu, 2, pivoti + slopei * dm);

    // Observed colors
    gsl_vector *colors = gsl_vector_alloc(3);
    gsl_vector_set(colors, 0, m_g - m_r);  // g - r
    gsl_vector_set(colors, 1, m_r - m_i);  // r - i
    gsl_vector_set(colors, 2, m_i - m_z);  // i - z

    // Inline chi-squared computation
    gsl_vector *diff = gsl_vector_alloc(3);
    gsl_vector_memcpy(diff, colors);
    gsl_vector_sub(diff, mu);  // diff = colors - mu

    gsl_vector *tmp = gsl_vector_alloc(3);
    gsl_blas_dsymv(CblasUpper, 1.0, cov_inv, diff, 0.0, tmp);  // tmp = cov_inv * diff

    double chisq;
    gsl_blas_ddot(diff, tmp, &chisq);  // chisq = diff^T * cov_inv * diff

    // Cleanup
    gsl_vector_free(mu);
    gsl_vector_free(colors);
    gsl_vector_free(diff);
    gsl_vector_free(tmp);
    gsl_matrix_free(cov_copy);
    gsl_matrix_free(cov_inv);
    gsl_permutation_free(perm);

    return chisq;
}

//This function gets the random colors of the centrals, based on the based on P(L|M) and the color model of Rykoff et al 2014
gsl_vector * find_galaxy_colors_centrals(double redshift, gsl_rng *r, double m_z, double corr_coeff){
  double m_star_z = get_mstar(redshift);
  //from pivot, slope, sigma values in calibration files, see get_redmappter_values.py in home directory
  double reds[15] = {0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5, 0.55, 0.6, 0.65, 0.7, 0.75, 0.8};
  double pivotsi[15] = {0.26434153,0.2978169,0.30353874,0.29578754,0.30042472,0.30419052,0.32863367,0.3527294,0.38009438,0.4007762,0.4249712,0.4452675,0.45719853,0.4888765,0.5144802};
  double slopesi[15] = {-0.00976994,-0.00838406,-0.00699819,-0.00577208,-0.00454596,-0.00419332,-0.00384067,-0.00367237,-0.00350406,-0.00359702,-0.00368999,-0.00355424,-0.00341849,-0.00462805,-0.0058376};
  double sigmasi[15] = {0.01615826,0.01565153,0.0151448,0.01463806,0.01568824,0.01673841,0.01778858,0.01902652,0.02026447,0.02150242,0.02357815,0.02565387,0.0277296,0.03111006,0.03449051};
  double pivotsr[15] = {0.3985091,0.39426523,0.41740182,0.45329344,0.4943152,0.5390563,0.5685998,0.618184,0.7057534,0.81192684,0.9290929,1.0187784,1.0947056,1.1628588,1.2442836};
  double slopesr[15] = {-0.01245584,-0.00958611,-0.00671639,-0.00677718,-0.00683798,-0.00774615,-0.00865432,-0.01038886,-0.01212339,-0.01342802,-0.01473265,-0.01773969,-0.02074674,-0.02419447,-0.0276422};
  double sigmasr[15] = {0.01810592,0.01736062,0.01661532,0.01587003,0.01729055,0.01871106,0.02013158,0.02331199,0.02649241,0.02967282,0.03450201,0.03933118,0.04416036,0.05039145,0.05662253};
  double pivotsg[15] = {0.9110348,1.0481297,1.198507,1.3514793,1.4782226,1.6062269,1.7009772,1.7321857,1.7564543,1.7555407,1.7490166,1.7627976,1.7711396,1.7266693,1.6620319};
  double slopesg[15] = {-0.020915,-0.02128445,-0.02165389,-0.02400364,-0.02635339,-0.02973466,-0.03311593,-0.03390401,-0.03469209,-0.03307269,-0.03145328,-0.04122003,-0.0509868,-0.08617612,-0.12136545};
  double sigmasg[15] = {0.02685739,0.02810269,0.02934798,0.03059327,0.03627098,0.04194869,0.0476264,0.05308582,0.05854523,0.06400465,0.08127777,0.09855086,0.11582398,0.15355713,0.19129027};

  double pivoti=0, slopei=0, sigmai=0, pivotr=0, sloper=0, sigmar=0, pivotg=0, slopeg=0, sigmag=0;
  const int N = sizeof(reds) / sizeof(reds[0]);
  // Handle below minimum redshift
  if (redshift <= reds[0]) {
    pivoti = pivotsi[0]; slopei = slopesi[0]; sigmai = sigmasi[0];
    pivotr = pivotsr[0]; sloper = slopesr[0]; sigmar = sigmasr[0];
    pivotg = pivotsg[0]; slopeg = slopesg[0]; sigmag = sigmasg[0];
  } else if (redshift >= reds[N-1]) {
    // Handle above maximum redshift
    pivoti = pivotsi[N-1]; slopei = slopesi[N-1]; sigmai = sigmasi[N-1];
    pivotr = pivotsr[N-1]; sloper = slopesr[N-1]; sigmar = sigmasr[N-1];
    pivotg = pivotsg[N-1]; slopeg = slopesg[N-1]; sigmag = sigmasg[N-1];
  } else {
    for (int i = 1; i < N; i++) {
      if (redshift < reds[i]) {
        double z1 = reds[i - 1], z2 = reds[i], f = (redshift - z1) / (z2 - z1);
        pivoti = pivotsi[i - 1] + f * (pivotsi[i] - pivotsi[i - 1]);
        slopei = slopesi[i - 1] + f * (slopesi[i] - slopesi[i - 1]);
        sigmai = sigmasi[i - 1] + f * (sigmasi[i] - sigmasi[i - 1]);
        pivotr = pivotsr[i - 1] + f * (pivotsr[i] - pivotsr[i - 1]);
        sloper = slopesr[i - 1] + f * (slopesr[i] - slopesr[i - 1]);
        sigmar = sigmasr[i - 1] + f * (sigmasr[i] - sigmasr[i - 1]);
        pivotg = pivotsg[i - 1] + f * (pivotsg[i] - pivotsg[i - 1]);
        slopeg = slopesg[i - 1] + f * (slopesg[i] - slopesg[i - 1]);
        sigmag = sigmasg[i - 1] + f * (sigmasg[i] - sigmasg[i - 1]);
        break;
      }
    }
  }

  gsl_vector *mu = gsl_vector_alloc(3);
  double dm = m_z - m_star_z;
  gsl_vector_set(mu, 2, pivoti + slopei * dm);
  gsl_vector_set(mu, 1, pivotr + sloper * dm);
  gsl_vector_set(mu, 0, pivotg + slopeg * dm);
  //covariance matrix
  gsl_matrix *L = gsl_matrix_calloc(3,3);
  //make this covmat from redmapper calibration iter1_pars
  double covmat[3*3] = { 
    sigmag*sigmag, corr_coeff*sigmag*sigmar, corr_coeff*sigmag*sigmai,
    corr_coeff*sigmag*sigmar, sigmar*sigmar, corr_coeff*sigmar*sigmai,
    corr_coeff*sigmag*sigmai, corr_coeff*sigmar*sigmai, sigmai*sigmai
  };
  gsl_matrix_const_view mat = gsl_matrix_const_view_array(covmat, 3, 3);
  gsl_matrix_memcpy(L, &mat.matrix);
  gsl_linalg_cholesky_decomp1(L);
  gsl_vector * res = gsl_vector_alloc(3);
  gsl_ran_multivariate_gaussian(r, mu, L, res);

  //pivot +- random variation
  double pivg = gsl_vector_get(res, 0);
  double pivr = gsl_vector_get(res, 1);
  double pivi = gsl_vector_get(res, 2);
  //add slope + m_z
  double m_i = m_z + pivi;
  double m_r = m_i + pivr;
  double m_g = m_r + pivg;
  gsl_vector * mags = gsl_vector_calloc(4);
  gsl_vector_set(mags, 0, m_z);
  gsl_vector_set(mags, 1, m_i);
  gsl_vector_set(mags, 2, m_r);
  gsl_vector_set(mags, 3, m_g);

  gsl_vector_free(mu);
  gsl_matrix_free(L);
  gsl_vector_free(res);

  return mags;
}

// Draw a random z-band magnitude from a Schechter distribution
double draw_from_schechter(SchechterDist *dist, gsl_rng *r) {
    double u = gsl_rng_uniform(r);

    // Binary search in CDF
    int low = 0, high = dist->Nbins - 1;
    while (high - low > 1) {
        int mid = (low + high) / 2;
        if (dist->CDF[mid] < u) {
            low = mid;
        } else {
            high = mid;
        }
    }

    // Linear interpolation between bins
    double M1 = dist->M_vals[low];
    double M2 = dist->M_vals[high];
    double C1 = dist->CDF[low];
    double C2 = dist->CDF[high];

    if (fabs(C2 - C1) < 1e-12) return M1;  // avoid division by zero

    double t = (u - C1) / (C2 - C1);
    return M1 + t * (M2 - M1);
}

// Wrapper: pick from bright or faint Schechter distribution
double draw_from_schechter_split(SchechterSplit *ss, gsl_rng *r, int over_flag) {
    if (over_flag) {
        return draw_from_schechter(ss->faint, r); // over (dim)
    } else {
        return draw_from_schechter(ss->bright, r);  // below (bright)
    }
}

//This function gets the random colors of the galaxies, based on the based on the luminosity filter from Rykoff et al 2014
gsl_vector * find_galaxy_colors(double redshift, gsl_rng *r, SchechterSplit *ss, int over_flag, double corr_coeff){
  double m_star_z = get_mstar(redshift);
  //from pivot, slope, sigma values in calibration files, see get_redmappter_values.py in home directory
  double reds[15] = {0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5, 0.55, 0.6, 0.65, 0.7, 0.75, 0.8};
  double pivotsi[15] = {0.26434153,0.2978169,0.30353874,0.29578754,0.30042472,0.30419052,0.32863367,0.3527294,0.38009438,0.4007762,0.4249712,0.4452675,0.45719853,0.4888765,0.5144802};
  double slopesi[15] = {-0.00976994,-0.00838406,-0.00699819,-0.00577208,-0.00454596,-0.00419332,-0.00384067,-0.00367237,-0.00350406,-0.00359702,-0.00368999,-0.00355424,-0.00341849,-0.00462805,-0.0058376};
  double sigmasi[15] = {0.01615826,0.01565153,0.0151448,0.01463806,0.01568824,0.01673841,0.01778858,0.01902652,0.02026447,0.02150242,0.02357815,0.02565387,0.0277296,0.03111006,0.03449051};
  double pivotsr[15] = {0.3985091,0.39426523,0.41740182,0.45329344,0.4943152,0.5390563,0.5685998,0.618184,0.7057534,0.81192684,0.9290929,1.0187784,1.0947056,1.1628588,1.2442836};
  double slopesr[15] = {-0.01245584,-0.00958611,-0.00671639,-0.00677718,-0.00683798,-0.00774615,-0.00865432,-0.01038886,-0.01212339,-0.01342802,-0.01473265,-0.01773969,-0.02074674,-0.02419447,-0.0276422};
  double sigmasr[15] = {0.01810592,0.01736062,0.01661532,0.01587003,0.01729055,0.01871106,0.02013158,0.02331199,0.02649241,0.02967282,0.03450201,0.03933118,0.04416036,0.05039145,0.05662253};
  double pivotsg[15] = {0.9110348,1.0481297,1.198507,1.3514793,1.4782226,1.6062269,1.7009772,1.7321857,1.7564543,1.7555407,1.7490166,1.7627976,1.7711396,1.7266693,1.6620319};
  double slopesg[15] = {-0.020915,-0.02128445,-0.02165389,-0.02400364,-0.02635339,-0.02973466,-0.03311593,-0.03390401,-0.03469209,-0.03307269,-0.03145328,-0.04122003,-0.0509868,-0.08617612,-0.12136545};
  double sigmasg[15] = {0.02685739,0.02810269,0.02934798,0.03059327,0.03627098,0.04194869,0.0476264,0.05308582,0.05854523,0.06400465,0.08127777,0.09855086,0.11582398,0.15355713,0.19129027};

  double pivoti=0, slopei=0, sigmai=0, pivotr=0, sloper=0, sigmar=0, pivotg=0, slopeg=0, sigmag=0;
  const int N = sizeof(reds) / sizeof(reds[0]);
  // Handle below minimum redshift
  if (redshift <= reds[0]) {
    pivoti = pivotsi[0]; slopei = slopesi[0]; sigmai = sigmasi[0];
    pivotr = pivotsr[0]; sloper = slopesr[0]; sigmar = sigmasr[0];
    pivotg = pivotsg[0]; slopeg = slopesg[0]; sigmag = sigmasg[0];
  } else if (redshift >= reds[N-1]) {
    // Handle above maximum redshift
    pivoti = pivotsi[N-1]; slopei = slopesi[N-1]; sigmai = sigmasi[N-1];
    pivotr = pivotsr[N-1]; sloper = slopesr[N-1]; sigmar = sigmasr[N-1];
    pivotg = pivotsg[N-1]; slopeg = slopesg[N-1]; sigmag = sigmasg[N-1];
  } else {
    for (int i = 1; i < N; i++) {
      if (redshift < reds[i]) {
        double z1 = reds[i - 1], z2 = reds[i], f = (redshift - z1) / (z2 - z1);
        pivoti = pivotsi[i - 1] + f * (pivotsi[i] - pivotsi[i - 1]);
        slopei = slopesi[i - 1] + f * (slopesi[i] - slopesi[i - 1]);
        sigmai = sigmasi[i - 1] + f * (sigmasi[i] - sigmasi[i - 1]);
        pivotr = pivotsr[i - 1] + f * (pivotsr[i] - pivotsr[i - 1]);
        sloper = slopesr[i - 1] + f * (slopesr[i] - slopesr[i - 1]);
        sigmar = sigmasr[i - 1] + f * (sigmasr[i] - sigmasr[i - 1]);
        pivotg = pivotsg[i - 1] + f * (pivotsg[i] - pivotsg[i - 1]);
        slopeg = slopesg[i - 1] + f * (slopesg[i] - slopesg[i - 1]);
        sigmag = sigmasg[i - 1] + f * (sigmasg[i] - sigmasg[i - 1]);
        break;
      }
    }
  }
  double m_z = draw_from_schechter_split(ss, r, over_flag);

  //TEST MULTIVARIATE GAUSSIAN STUFF
  //mean of the three distributions - the pivots
  gsl_vector *mu = gsl_vector_alloc(3);
  double dm = m_z - m_star_z;
  gsl_vector_set(mu, 2, pivoti + slopei * dm);
  gsl_vector_set(mu, 1, pivotr + sloper * dm);
  gsl_vector_set(mu, 0, pivotg + slopeg * dm);
  //covariance matrix
  gsl_matrix *L = gsl_matrix_calloc(3,3);
  //make this covmat from redmapper calibration iter1_pars
  double covmat[3*3] = { 
    sigmag*sigmag, corr_coeff*sigmag*sigmar, corr_coeff*sigmag*sigmai,
    corr_coeff*sigmag*sigmar, sigmar*sigmar, corr_coeff*sigmar*sigmai,
    corr_coeff*sigmag*sigmai, corr_coeff*sigmar*sigmai, sigmai*sigmai
  };
  gsl_matrix_const_view mat = gsl_matrix_const_view_array(covmat, 3,3);
  gsl_matrix_memcpy(L, &mat.matrix);
  gsl_linalg_cholesky_decomp1(L);
  gsl_vector * res = gsl_vector_alloc(3);
  gsl_ran_multivariate_gaussian(r, mu, L, res);
  //pivot +- random variation
  double pivg = gsl_vector_get(res, 0);
  double pivr = gsl_vector_get(res, 1);
  double pivi = gsl_vector_get(res, 2);
  //add slope + m_z
  double m_i = m_z + pivi;
  double m_r = m_i + pivr;
  double m_g = m_r + pivg;
  gsl_vector * mags = gsl_vector_calloc(4);
  gsl_vector_set(mags, 0, m_z);
  gsl_vector_set(mags, 1, m_i);
  gsl_vector_set(mags, 2, m_r);
  gsl_vector_set(mags, 3, m_g);

  gsl_vector_free(mu);
  gsl_matrix_free(L);
  gsl_vector_free(res);

  return mags;
}

int * find_satellites(struct halo halos[], double logM0, double logM1, double alpha, 
                      unsigned long int N_h, unsigned long int *Nsat, unsigned long int *Nsat_high, 
                      gsl_rng *r, unsigned long int *N_sat_over, unsigned long int *N_sat_over_high, 
                      double sigintsq, double beta_M, double beta_alpha) {
  /*This function determines how many satellite galaxies each halo has using the same Zehavi 2011 prescription*/ 
  int i = 0;
  unsigned long int j = 0;
  unsigned long int k = 0;
  unsigned long int l = 0;
  unsigned long int m = 0;
  int * satellites = malloc(4*N_h*sizeof(int));
  unsigned long int a = 0;
  
  for(a = 0; a < N_h; a++){
    //double env_rank = (double)halos[a].env_percentile;
    double env_rank = 0;
    double redshift = halos[a].redshift;
    SchechterSplit *ss = get_schechter_for_z(redshift);
    double m_star_z = get_mstar(redshift);
    double M_split = m_star_z - 2.5f*log10(0.2f);
    int idx_split = 0;
    for (int ii = 0; ii < ss->full->Nbins; ii++) {
      if (ss->full->M_vals[ii] >= M_split) {
        idx_split = ii;
        break;
      }
    }
    double frac_below = ss->full->CDF[idx_split];          // galaxies brighter than M_split
    double frac_above = 1.0f - frac_below;             // galaxies fainter than M_split
    double ratio = frac_above / frac_below;            // relative weighting

    double M0 = pow(10.0, logM0);
    //OLD ANDRES EVOLUTION
    //double logM1_init = logM1;      
    //double logM1 = logM1_init  + slope * (redshift - z_pivot) + q_sat * (env_rank - 0.5f);

    double red = (1+redshift)/1.425;
    double logM1_eff = logM1 * pow(red, beta_M);        // ← local, not modifying logM1
    double alpha_eff = alpha + beta_alpha * (redshift - 0.425);  // ← same
    double M1 = pow(10.0, logM1_eff);
		      
    double M = halos[a].mass; //Come back to this once hdf5 is figured out
    double mean_sat;

    if(M < M0){
      mean_sat = 0.0; /* Enforcing the satellite cutoff */
        
      unsigned int N_sat_this_halo = 0; /* No satellites */
      j = j + N_sat_this_halo;
      satellites[i] = N_sat_this_halo;
      i = i+1;

      unsigned int N_sat_this_halo_high = 0; /* No satellites */
      l = l + N_sat_this_halo_high;
      satellites[i] = N_sat_this_halo_high;
      i = i+1;

      unsigned int N_sat_over_this_halo = 0;  /* No satellites */
      k = k + N_sat_over_this_halo;
      satellites[i] = N_sat_over_this_halo;
      i = i+1;

      unsigned int N_sat_over_this_halo_high = 0; /* No satellites */
      m = m + N_sat_over_this_halo_high;
      satellites[i] = N_sat_over_this_halo_high;
      i = i+1;
    }
    else{
      mean_sat = pow(((M - M0)/M1), alpha_eff);	 
      mean_sat = log(mean_sat) + sqrt(sigintsq)*gsl_ran_gaussian(r, 1);
      mean_sat = exp(mean_sat); 
  
      unsigned int N_sat_this_halo = gsl_ran_poisson(r, mean_sat); /* Drawing from Poisson distribution centered at mean_sat to determine Nsat */
      j = j + N_sat_this_halo;
      satellites[i] = N_sat_this_halo;
      i = i+1;
      //CHISQ
      double cdf = gsl_cdf_chisq_P(10.0, 3);
      double proportion_above = 1.0 - cdf;
      unsigned int N_sat_this_halo_high = gsl_ran_poisson(r, mean_sat*proportion_above);
      l = l + N_sat_this_halo_high;
      satellites[i] = N_sat_this_halo_high;
      i = i+1;

      //define the number of satellites over m_star_z
      //determine how many galaxies past m_star there are, get ratio to regular
      unsigned int N_sat_over_this_halo = gsl_ran_poisson(r, mean_sat*ratio);
      k = k + N_sat_over_this_halo;
      satellites[i] = N_sat_over_this_halo;
      i = i+1;

      //CHISQ
      unsigned int N_sat_over_this_halo_high = gsl_ran_poisson(r, mean_sat*ratio*proportion_above);
      m = m + N_sat_over_this_halo_high;
      satellites[i] = N_sat_over_this_halo_high;
      i = i+1;
    }
  }
  *Nsat = j;
  *N_sat_over = k;
  *Nsat_high = l;
  *N_sat_over_high = m;

  return satellites;
}

galaxy * pick_NFW_satellites(struct halo host, int N_sat, int N_sat_high,
                              int N_sat_over, int N_sat_over_high,
                              double Acon, gsl_rng *r,
                              double corr_coeff) {
  /* This function determines the spatial distribution of the satellite galaxies */
  /* Galaxies are NFW-distributed using results from Correa et al. 2015 */
  /* We allow for a deviation from NFW in the galaxy distribution by a factor of r^delta_gamma */
  double redshift = host.redshift;
  double alpha = 1.62774 - 0.2458*(1.0 + redshift) + 0.01716*pow(1.0 + redshift, 2.0);
  double beta = 1.66079 + 0.00359*(1.0 + redshift) - 1.6901*pow(1.0 + redshift, 0.00417);
  double gamma = -0.02049 + 0.0253*pow(1.0 + redshift ,-0.1044);
  double logM = log10(host.mass), x0 = host.X, y0 = host.Y, z0 = host.Z;
  double exponent = alpha + beta*logM*(1.0 + gamma*pow(logM, 2.0)); /* Fit from Correa et al. 2015 */
  double cvir, Rvir;
  double M = host.mass, Grav = 4.301744 * pow(10, -9); /* Gravitational constant in (km/s)^2 (Mpc/Msun); G = 6.6743e-11 m^3 / ( kg s^2); (3.086e22)^-1 Mpc / m; 1.989e30 kg/Msun */
	
  cvir = Acon*sqrt(2.0)*pow(10.0, exponent); /* Approximate factor to rescale Rvir between crit, matter */
  Rvir = host.R;
  
  
  /* pre-compute NFW profile for this satellite */
  double CDF[1000];
  size_t i;
  /* double prefac = (1.0 + cvir) / ( 2.0 + del_gamma - (1.0 + del_gamma)*gsl_sf_hyperg_2F1(1.0, 1.0, 3.0 + del_gamma, cvir/(1.0 + cvir)) ); */
  double prefac = 1.0 / ( log( 1.0 + cvir ) - (cvir / ( 1.0 + cvir )) ); /* Prefactor 1/A(c_vir) */
  double f_c_vir = (double)cvir;

  for(i=0; i<1000; i++){
      double x = (double)i / 1000.0;
      CDF[i] = prefac * ( log( 1.0 + x * f_c_vir ) - (x * f_c_vir / ( 1.0 + x*f_c_vir )) );
      /* CDF[i] = prefac * pow( x, (2.0 + del_gamma) ) * ( 2.0 + del_gamma - (1.0 + del_gamma)*gsl_sf_hyperg_2F1(1.0, 1.0, 3.0 + del_gamma, x*cvir/(x*cvir + 1.0)) ) / (1 + cvir*x); */
    }

  //assign total amount of gals
  SchechterSplit *ss = get_schechter_for_z(redshift);
  int total = N_sat + N_sat_high + N_sat_over + N_sat_over_high;
  galaxy *coords = malloc(total * sizeof(galaxy));

  int n1 = 0, n2 = 0; // N_sat, N_sat_high
  while (n1 < N_sat || n2 < N_sat_high) {
    double frac = NFW_CDF_sampler(&CDF[0], r);
    double R = Rvir * frac;
    double enc_mass = M * prefac * ( log( 1.0 + frac * f_c_vir ) - (frac * f_c_vir / ( 1.0 + frac*f_c_vir )) );
    double phi = 2.0*M_PI*gsl_rng_uniform(r), costheta = 2.0*gsl_rng_uniform(r) - 1.0; /* Sphere point picking */
    double sintheta = sqrt(1.0 - costheta*costheta);
    double x = R*sintheta*cos(phi)+x0 , y = R*sintheta*sin(phi)+y0 , z = R*costheta+z0; /* Satellite Galaxy Coordinates */
    gsl_vector *mags = find_galaxy_colors(redshift, r, ss, 0, corr_coeff);
    double m_z = gsl_vector_get(mags, 0);
    double m_i = gsl_vector_get(mags, 1);
    double m_r = gsl_vector_get(mags, 2);
    double m_g = gsl_vector_get(mags, 3);
    gsl_vector_free(mags);

    double chisq = compute_chisq(m_g, m_r, m_i, m_z, redshift, corr_coeff);
    if (chisq < 10.0 && n1 < N_sat) {
      coords[n1].X = x;
      coords[n1].Y = y;
      coords[n1].Z = z;
      coords[n1].M_Z = m_z;
      coords[n1].M_I = m_i;
      coords[n1].M_R = m_r;
      coords[n1].M_G = m_g;
      coords[n1].sim_chisq = chisq;
      coords[n1].redshift = redshift;
      n1++;
    } else if (chisq >= 10.0 && n2 < N_sat_high) {
      coords[N_sat + n2].X = x;
      coords[N_sat + n2].Y = y;
      coords[N_sat + n2].Z = z;
      coords[N_sat + n2].M_Z = m_z;
      coords[N_sat + n2].M_I = m_i;
      coords[N_sat + n2].M_R = m_r;
      coords[N_sat + n2].M_G = m_g;
      coords[N_sat + n2].sim_chisq = chisq;
      coords[N_sat + n2].redshift = redshift;
      n2++;
    }
  }

  int n3 = 0, n4 = 0; // N_sat_over, N_sat_over_high
  while (n3 < N_sat_over || n4 < N_sat_over_high) {
    double frac = NFW_CDF_sampler(&CDF[0], r);
    double R = Rvir * frac;
    double enc_mass = M * prefac * ( log( 1.0 + frac * f_c_vir ) - (frac * f_c_vir / ( 1.0 + frac*f_c_vir )) );
    double phi = 2.0*M_PI*gsl_rng_uniform(r), costheta = 2.0*gsl_rng_uniform(r) - 1.0; /* Sphere point picking */
    double sintheta = sqrt(1.0 - costheta*costheta);
    double x = R*sintheta*cos(phi)+x0 , y = R*sintheta*sin(phi)+y0 , z = R*costheta+z0; /* Satellite Galaxy Coordinates */
    gsl_vector *mags =  find_galaxy_colors(redshift, r, ss, 1, corr_coeff);
    double m_z = gsl_vector_get(mags, 0);
    double m_i = gsl_vector_get(mags, 1);
    double m_r = gsl_vector_get(mags, 2);
    double m_g = gsl_vector_get(mags, 3);
    gsl_vector_free(mags);

    double chisq = compute_chisq(m_g, m_r, m_i, m_z, redshift, corr_coeff);
    if (chisq < 10.0 && n3 < N_sat_over) {
      coords[N_sat + N_sat_high + n3].X = x;
      coords[N_sat + N_sat_high + n3].Y = y;
      coords[N_sat + N_sat_high + n3].Z = z;
      coords[N_sat + N_sat_high + n3].M_Z = m_z;
      coords[N_sat + N_sat_high + n3].M_I = m_i;
      coords[N_sat + N_sat_high + n3].M_R = m_r;
      coords[N_sat + N_sat_high + n3].M_G = m_g;
      coords[N_sat + N_sat_high + n3].sim_chisq = chisq;
      coords[N_sat + N_sat_high + n3].redshift = redshift;
      n3++;
    } else if (chisq >= 10.0 && n4 < N_sat_over_high) {
      coords[N_sat + N_sat_high + N_sat_over + n4].X = x;
      coords[N_sat + N_sat_high + N_sat_over + n4].Y = y;
      coords[N_sat + N_sat_high + N_sat_over + n4].Z = z;
      coords[N_sat + N_sat_high + N_sat_over + n4].M_Z = m_z;
      coords[N_sat + N_sat_high + N_sat_over + n4].M_I = m_i;
      coords[N_sat + N_sat_high + N_sat_over + n4].M_R = m_r;
      coords[N_sat + N_sat_high + N_sat_over + n4].M_G = m_g;
      coords[N_sat + N_sat_high + N_sat_over + n4].sim_chisq = chisq;
      coords[N_sat + N_sat_high + N_sat_over + n4].redshift = redshift;
      n4++;
    }
  }
  return coords;
}

inline double wrap_periodic(double x, double Lbox) {
  if((x < Lbox) && (x >= 0.)){
    return x;
  } else if (x >= Lbox){
    return (x-Lbox);
  } else if (x < 0.){
    return (x+Lbox);
  }
}

void populate_hod(double L_amp, double sigma_L, double logM0, double logM1, double alpha, 
                  double Acon, unsigned long int seed, double corr_coeff, double sigintsq, 
                  double beta_L, double gamma_L, double beta_M, double beta_alpha,
                  char *input_fname, char *output_fname, char *env_fname) {
  
  herr_t status;
  size_t NumData;
  hostDMH *data;
  
  unsigned long fNcen = 0;
  unsigned long Nsat;
  unsigned long Nsat_high;
  unsigned long N_sat_over;
  unsigned long N_sat_over_high;
	
  const gsl_rng_type * T;
  clock_t t; 
  gsl_rng * r;
  gsl_rng_env_setup();
  T = gsl_rng_default;
  r = gsl_rng_alloc(T);
  gsl_rng_set(r, seed); /* Seeding random distribution */
  init_schechter_table(2000);

  //read in data
  data = read_halo_hdf5(input_fname,"halos",&NumData);
  //halo_metadata *env;
  //size_t NumEnv;
  //env = read_env_hdf5(env_fname,"halos",&NumEnv);
  /* check that NumData == NumEnv */
  //if(!(NumEnv == NumData)) exit(1);

  /* Setup all halos to have a central */  
  hostDMH *cenhalos = data; //Central Coordinates
  int Ncen = (int)NumData; // every halo has a central
  galaxy * cens = malloc(Ncen*sizeof(galaxy));

  double time_taken;
  t = clock();
  //**********************************/
  //DETERMINING PROPERTIES OF CENTRALS
  //**********************************/
  double epsilon = 0.072;
  double M_pk = pow(10,11.46);
  double mt = pow(10,11.58);
  double lam = 1.82;
  double theta = 1.53;
  double xi = 0.78;
  double m_zp = 30;
  double lum_zp = pow(10, 0.4*m_zp);

  for(int i=0; i<Ncen; i++){
    clock_t b = clock();
    double redshift = cenhalos[i].redshift;
    double mass = cenhalos[i].mass;
    double red = (1+redshift)/1.425;
    double L_amp_shift = exp(log(L_amp) + beta_L * log(red) + gamma_L * pow(log(red), 2.0));
    double mpk_ratio = mass/M_pk;
    double mt_ratio = mass/mt;

    double lum = mass*((epsilon * pow(mpk_ratio,lam)) / ((1 + pow(mpk_ratio, theta)) * (1 + pow(mt_ratio,xi))));

    lum = pow(10,L_amp_shift)*lum;

    double lum_choose = pow(10, log10(lum) + gsl_ran_gaussian(r, sigma_L));
    double mag_z = m_zp - 2.5*log10(lum_choose/lum_zp);

    gsl_vector * mags = gsl_vector_alloc(4);
    gsl_vector *tmp_mags = find_galaxy_colors_centrals(redshift, r, mag_z, corr_coeff);
    gsl_vector_memcpy(mags, tmp_mags);
    gsl_vector_free(tmp_mags);
    double m_z = gsl_vector_get(mags, 0);
    double m_i = gsl_vector_get(mags, 1);
    double m_r = gsl_vector_get(mags, 2);
    double m_g = gsl_vector_get(mags, 3);

    double chisq = compute_chisq(m_g, m_r, m_i, m_z, redshift, corr_coeff);

    double x = cenhalos[i].X, y = cenhalos[i].Y, z = cenhalos[i].Z;
    cens[fNcen].X = x;
    cens[fNcen].Y = y;
    cens[fNcen].Z = z;
    cens[fNcen].M_Z = m_z;
    cens[fNcen].M_I = m_i;
    cens[fNcen].M_R = m_r;
    cens[fNcen].M_G = m_g;
    cens[fNcen].sim_chisq = chisq;
    cens[fNcen].redshift = cenhalos[i].redshift;
    cens[fNcen].haloid = (int)fNcen;
    cens[fNcen].host_mass = cenhalos[i].mass;
    cens[fNcen].cen_flag = 1;
    fNcen ++;
    if (i==0){
      b = clock()-b;
      time_taken = ((double)b)/CLOCKS_PER_SEC; // in seconds 
      printf("One Central Loop in %f seconds.\n", time_taken);
      fflush(stdout);
    }
  }
  printf("%d Centrals Found\n", fNcen);
  fflush(stdout);
  t = clock() - t; 
  time_taken = ((double)t)/CLOCKS_PER_SEC; // in seconds 
  printf("Central Colors Assigned in %f seconds\n", time_taken);
  fflush(stdout);

  t = clock();

  //********************************/
  // DETERMINING NUMBER OF SATELLITES
  //********************************/
  int *sats_stack; //Number of Satellites for each halo
  sats_stack = find_satellites(cenhalos, logM0, logM1, alpha, Ncen, &Nsat, &Nsat_high, r, &N_sat_over, &N_sat_over_high, sigintsq, beta_M, beta_alpha);
  int *sats = malloc(Ncen*sizeof(int));
  int *sats_high = malloc(Ncen*sizeof(int));
  int *oversats = malloc(Ncen*sizeof(int));
  int *oversats_high = malloc(Ncen*sizeof(int));
  int a = 0;
  int b = 0;
  int c = 0;
  int d = 0;
  for(int i = 0; i < 4*Ncen; i += 4){
    sats[a++]          = sats_stack[i];
    sats_high[b++]     = sats_stack[i + 1];
    oversats[c++]      = sats_stack[i + 2];
    oversats_high[d++] = sats_stack[i + 3];
  }
  printf("SAT NUM:\n");
  printf("%ld\n", Nsat);
  printf("%ld\n", Nsat_high);
  printf("%ld\n", N_sat_over);
  printf("%ld\n", N_sat_over_high);

  t = clock() - t; 
  time_taken = ((double)t)/CLOCKS_PER_SEC; // in seconds 
  printf("Satellites found in %f seconds\n", time_taken);
  fflush(stdout);


  t = clock();

  //********************************/
  // DETERMINING SATELITE PROPERTIES
  //********************************/
  int j,k,l=0;
  galaxy * coords;
  coords = malloc((Nsat + N_sat_over + Nsat_high + N_sat_over_high)*sizeof(galaxy));

  for(j=0; j<Ncen; j++){
    clock_t b = clock();
    if(sats[j] > 0 || sats_high[j] > 0 || oversats[j] > 0 || oversats_high[j] > 0){
      galaxy * halosats = pick_NFW_satellites(cenhalos[j], sats[j], sats_high[j], oversats[j], oversats_high[j], Acon, r, corr_coeff);  
	    for(k=0; k<(sats[j]+sats_high[j]+oversats[j]+oversats_high[j]); k++){ 
	      double x = halosats[k].X, y = halosats[k].Y, z = halosats[k].Z;
	      coords[l].X = x;
	      coords[l].Y = y;
	      coords[l].Z = z;
        coords[l].M_Z = halosats[k].M_Z;
        coords[l].M_I = halosats[k].M_I;
        coords[l].M_R = halosats[k].M_R;
        coords[l].M_G = halosats[k].M_G;
        coords[l].sim_chisq = halosats[k].sim_chisq;
        coords[l].redshift = halosats[k].redshift;
        coords[l].haloid = (int)j;
        coords[l].host_mass = cenhalos[j].mass;
        coords[l].cen_flag = 0;
	      l++;
	    }
    free(halosats);
    }
    if (j==0){
      b = clock()-b;
      time_taken = ((double)b)/CLOCKS_PER_SEC; // in seconds 
      printf("One Satelite Loop in %f seconds.\n", time_taken);
      fflush(stdout);
    }
  }

  t = clock() - t; 
  time_taken = ((double)t)/CLOCKS_PER_SEC; // in seconds 
  printf("Satelites Colors Assigned in %f seconds\n", time_taken);
  fflush(stdout);

  free(sats);
  free(oversats);
  free(sats_high);
  free(oversats_high);
  free(cenhalos);

  unsigned long int len = Nsat + Nsat_high + fNcen + N_sat_over + N_sat_over_high;
  galaxy *HODgals = malloc(len*sizeof(galaxy));

  for(int i=0; i<fNcen;i++){
      HODgals[i].X = cens[i].X;
      HODgals[i].Y = cens[i].Y;
      HODgals[i].Z = cens[i].Z;
      HODgals[i].M_Z = cens[i].M_Z;
      HODgals[i].M_I = cens[i].M_I;
      HODgals[i].M_R = cens[i].M_R;
      HODgals[i].M_G = cens[i].M_G;
      HODgals[i].sim_chisq = cens[i].sim_chisq;
      HODgals[i].redshift = cens[i].redshift;
      HODgals[i].haloid = cens[i].haloid;
      HODgals[i].host_mass = cens[i].host_mass;
      HODgals[i].cen_flag = cens[i].cen_flag;
      HODgals[i].id = i;
     }
  
  free(cens);
  for(int i=0; i<(Nsat + Nsat_high + N_sat_over + N_sat_over_high); i++){	  
      HODgals[i+fNcen].X = coords[i].X;
      HODgals[i+fNcen].Y = coords[i].Y;
      HODgals[i+fNcen].Z = coords[i].Z;
      HODgals[i+fNcen].M_Z = coords[i].M_Z;
      HODgals[i+fNcen].M_I = coords[i].M_I;
      HODgals[i+fNcen].M_R = coords[i].M_R;
      HODgals[i+fNcen].M_G = coords[i].M_G;
      HODgals[i+fNcen].sim_chisq = coords[i].sim_chisq;
      HODgals[i+fNcen].redshift = coords[i].redshift;
      HODgals[i+fNcen].haloid = coords[i].haloid;
      HODgals[i+fNcen].host_mass = coords[i].host_mass;
      HODgals[i+fNcen].cen_flag = coords[i].cen_flag;
      HODgals[i+fNcen].id = i+fNcen;
  }
  free(coords);

  printf("%ld Galaxies Found\n", len);
  fflush(stdout);

  printf("Satellites Found. Writing to HDF5 file: %s\n", output_fname);
  status = write_gal_hdf5(output_fname, "particles", (size_t)len, HODgals);
  
  free(HODgals);
  
  gsl_rng_free(r);

  for(int i = 0; i < NZ; i++){
    free_schechter_split(schechter_table[i]);
  }
}
