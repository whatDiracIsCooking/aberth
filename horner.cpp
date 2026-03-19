#include <vector>
#include <complex>
#include <cmath>
#include <cassert>
#include <cstdio>
#include <numeric>

namespace aberth
{

  //----------------------------------------------------------------------------//
  //! Paterson-Stockmeyer polynomial evaluation
  //!
  //! For a polynomial of degree n with coefficients coeffs[0..n],
  //! choose block size s ~ sqrt(n+1). Rewrite the polynomial as:
  //!
  //!   p(x) = B_0(x) + B_1(x)*x^s + B_2(x)*x^(2s) + ...
  //!
  //! where each B_i is a polynomial of degree < s. Precompute x, x^2, ..., x^s,
  //! evaluate each B_i with those powers, then combine via Horner in x^s.
  //!
  //! Total multiplications: O(sqrt(n)) instead of O(n) for naive Horner.
  //----------------------------------------------------------------------------//
  template <typename T>
  std::complex<T> patersonStockmeyer(
      const std::vector<std::complex<T>>& coeffs,
      const std::complex<T> x)
  {
    if (coeffs.empty()) return {0, 0};

    const unsigned int n = coeffs.size(); // number of coefficients
    if (n == 1) return coeffs[0];

    // choose block size s = ceil(sqrt(n))
    const unsigned int s = static_cast<unsigned int>(std::ceil(std::sqrt(static_cast<double>(n))));

    // precompute x^1, x^2, ..., x^s
    std::vector<std::complex<T>> xpow(s + 1);
    xpow[0] = {1, 0};
    for (unsigned int i = 1; i <= s; i++) {
      xpow[i] = xpow[i - 1] * x;
    }

    // number of blocks
    const unsigned int nblocks = (n + s - 1) / s;

    // evaluate each block B_i(x) = sum_{j=0}^{s-1} coeffs[i*s + j] * x^j
    std::vector<std::complex<T>> blockVals(nblocks, {0, 0});
    for (unsigned int i = 0; i < nblocks; i++) {
      for (unsigned int j = 0; j < s; j++) {
        unsigned int idx = i * s + j;
        if (idx < n) {
          blockVals[i] += coeffs[idx] * xpow[j];
        }
      }
    }

    // combine blocks via Horner's method in x^s
    // p(x) = B_0 + x^s * (B_1 + x^s * (B_2 + ... ))
    std::complex<T> result = blockVals[nblocks - 1];
    for (int i = static_cast<int>(nblocks) - 2; i >= 0; i--) {
      result = blockVals[i] + result * xpow[s];
    }

    return result;
  }

  //----------------------------------------------------------------------------//
  //! naive Horner evaluation (for cross-validation in tests)
  //----------------------------------------------------------------------------//
  template <typename T>
  std::complex<T> hornerEval(
      const std::vector<std::complex<T>>& coeffs,
      const std::complex<T> x)
  {
    if (coeffs.empty()) return {0, 0};

    std::complex<T> val = coeffs.back();
    for (int i = static_cast<int>(coeffs.size()) - 2; i >= 0; i--) {
      val = coeffs[i] + val * x;
    }
    return val;
  }

  // explicit instantiations
  template std::complex<double> patersonStockmeyer<double>(
      const std::vector<std::complex<double>>&, const std::complex<double>);
  template std::complex<float> patersonStockmeyer<float>(
      const std::vector<std::complex<float>>&, const std::complex<float>);

  template std::complex<double> hornerEval<double>(
      const std::vector<std::complex<double>>&, const std::complex<double>);
  template std::complex<float> hornerEval<float>(
      const std::vector<std::complex<float>>&, const std::complex<float>);

} // namespace aberth


//----------------------------------------------------------------------------//
//! Tests
//----------------------------------------------------------------------------//
int main()
{
  using cd = std::complex<double>;
  namespace ab = aberth;

  bool passed = true;

  //--------------------------------------------------------------------------//
  // Sanity test 1: x = 0 => p(0) = coeffs[0]
  //--------------------------------------------------------------------------//
  {
    // p(x) = 3 + 2x + 5x^2 + x^3
    std::vector<cd> coeffs = {{3,0}, {2,0}, {5,0}, {1,0}};
    cd x = {0, 0};
    cd result = ab::patersonStockmeyer<double>(coeffs, x);
    if (std::abs(result - cd{3,0}) > 1e-12) {
      printf("FAILED: sanity test 1 (x=0), got (%f, %f)\n", result.real(), result.imag());
      passed = false;
    } else {
      printf("Passed: sanity test 1 (x=0)\n");
    }
  }

  //--------------------------------------------------------------------------//
  // Sanity test 2: x = 1 => p(1) = sum of coefficients
  //--------------------------------------------------------------------------//
  {
    // p(x) = 3 + 2x + 5x^2 + x^3, p(1) = 3+2+5+1 = 11
    std::vector<cd> coeffs = {{3,0}, {2,0}, {5,0}, {1,0}};
    cd x = {1, 0};
    cd result = ab::patersonStockmeyer<double>(coeffs, x);
    cd expected = {11, 0};
    if (std::abs(result - expected) > 1e-12) {
      printf("FAILED: sanity test 2 (x=1), got (%f, %f)\n", result.real(), result.imag());
      passed = false;
    } else {
      printf("Passed: sanity test 2 (x=1)\n");
    }
  }

  //--------------------------------------------------------------------------//
  // Basic test: cross-validate against naive Horner for x = 2.5 + 0.7i
  // on a degree-15 polynomial
  //--------------------------------------------------------------------------//
  {
    std::vector<cd> coeffs(16);
    for (unsigned int i = 0; i < 16; i++) {
      coeffs[i] = cd{static_cast<double>(i + 1), static_cast<double>(i % 3) - 1.0};
    }
    cd x = {2.5, 0.7};
    cd ps_result = ab::patersonStockmeyer<double>(coeffs, x);
    cd horner_result = ab::hornerEval<double>(coeffs, x);
    double err = std::abs(ps_result - horner_result);
    if (err > 1e-4) {
      printf("FAILED: cross-validation test, error = %e\n", err);
      printf("  PS:     (%f, %f)\n", ps_result.real(), ps_result.imag());
      printf("  Horner: (%f, %f)\n", horner_result.real(), horner_result.imag());
      passed = false;
    } else {
      printf("Passed: cross-validation test (error = %e)\n", err);
    }
  }

  if (passed) printf("All Paterson-Stockmeyer tests passed!\n");
  else { printf("Some tests FAILED.\n"); return 1; }

  return 0;
}
