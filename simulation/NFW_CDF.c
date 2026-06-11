#include "read_hdf5.h"

/**
 * @brief Samples a fractional virial radius from a pre-tabulated NFW cumulative
 *        distribution function using inverse-transform sampling.
 *
 * The NFW CDF is tabulated on a uniform grid of 1000 points spanning the
 * fractional radius x = r/r_vir ∈ [0, 1).  A uniform variate is drawn and the
 * CDF array is searched linearly to find the first bin whose cumulative
 * probability exceeds it.  The returned value is the corresponding fractional
 * radius, giving a radial sample that follows the projected NFW mass profile.
 *
 *
 * @param CDF  Pointer to a pre-computed NFW CDF array of length 1000, where
 *             CDF[i] = P(r/r_vir < i/1000) for the appropriate concentration.
 *             Must be monotonically non-decreasing and normalised to ≤ 1.
 * @param r    Pointer to an initialised GSL random number generator.
 * @return     Sampled fractional virial radius r/r_vir ∈ [0, 1).
 */
double NFW_CDF_sampler(double * restrict CDF, gsl_rng *r)
{
  /* This function calculates the radial CDF for a halo of a given concentration and implements a random sampling for the CDF*/

  double rando = gsl_rng_uniform(r);

  size_t j;

  for(j=0; j<1000; j++)
    {
      if(CDF[j]>rando)
	{
	  break;
	}
    }
  double R_frac = ((double)j) / 1000.0;
  return R_frac;
}
