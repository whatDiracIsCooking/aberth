#include <cassert>
#include <cmath>
#include <complex>
#include <cstdio>
#include <numeric>
#include <vector>

namespace aberth
{

  //----------------------------------------------------------------------------//
  //! Evaluate polynomial using Horner's method
  //! coeffs[i] is the coefficient of x^i (i.e. coeffs[0] is the constant term)
  //----------------------------------------------------------------------------//
  std::complex<double> horner(const std::vector<std::complex<double>> &coeffs,
                              const std::complex<double> x)
  {
    // initialize return value as leading coefficient
    std::complex<double> val = *coeffs.crbegin();
    for (auto it = ++coeffs.crbegin(); it < coeffs.crend(); it++) {
      val = *it + val * x;
    }
    return val;
  }

  //----------------------------------------------------------------------------//
  //! Evaluate polynomial using naive summation (for cross-validation)
  //----------------------------------------------------------------------------//
  std::complex<double> naiveEval(const std::vector<std::complex<double>> &coeffs,
                                 const std::complex<double> x)
  {
    std::complex<double> val = {0.0, 0.0};
    std::complex<double> xPow = {1.0, 0.0};
    for (unsigned int i = 0; i < coeffs.size(); i++) {
      val += coeffs[i] * xPow;
      xPow *= x;
    }
    return val;
  }

}

int main()
{
  namespace ab = aberth;

  // polynomial: 3x^3 + 2x^2 + x  (constant term is 0)
  std::vector<std::complex<double>> coeffs1 = {{0,0}, {1,0}, {2,0}, {3,0}};

  // polynomial: 1 + 2x + 3x^2 + 4x^3
  std::vector<std::complex<double>> coeffs2 = {{1,0}, {2,0}, {3,0}, {4,0}};

  //--------------------------------------------------------------------------//
  // Sanity test 1: x = 0, polynomial with zero constant term evaluates to 0
  //--------------------------------------------------------------------------//
  {
    std::complex<double> x = {0.0, 0.0};
    std::complex<double> result = ab::horner(coeffs1, x);
    assert(std::abs(result) < 1e-12);
    printf("PASS: sanity test 1 (x=0 -> p(x)=0)\n");
  }

  //--------------------------------------------------------------------------//
  // Sanity test 2: x = 1, polynomial evaluates to sum of coefficients
  //--------------------------------------------------------------------------//
  {
    std::complex<double> x = {1.0, 0.0};
    std::complex<double> result = ab::horner(coeffs2, x);
    std::complex<double> sum = std::accumulate(coeffs2.begin(), coeffs2.end(),
                                               std::complex<double>{0.0, 0.0});
    assert(std::abs(result - sum) < 1e-12);
    printf("PASS: sanity test 2 (x=1 -> p(x)=sum of coeffs)\n");
  }

  //--------------------------------------------------------------------------//
  // Basic test: x = 2.5, validate Horner against naive evaluation
  //--------------------------------------------------------------------------//
  {
    std::complex<double> x = {2.5, 0.0};
    std::complex<double> hornerResult = ab::horner(coeffs2, x);
    std::complex<double> naiveResult = ab::naiveEval(coeffs2, x);
    assert(std::abs(hornerResult - naiveResult) < 1e-12);
    printf("PASS: basic test (x=2.5, Horner matches naive eval)\n");
  }

  printf("All Horner tests passed!\n");
  return 0;
}
