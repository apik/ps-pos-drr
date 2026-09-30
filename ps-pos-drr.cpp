// Positivity bounds for phase-space integrals: example implementation.
//
// Conventions:
//   d = D - 2*ep,   g(d+2) = M(d)*g(d),   g_1(d) = 1,
//   X_D(ep) = P(D-2*ep)/P(D) * g(D-2*ep).
// The unknowns are the expansion coefficients of X at the reference D.
//
// Input files:
//   M: unexpanded rational DRR matrix in d, g(d+2) = M(d)*g(d), g_1(d) = 1.
//   C: unexpanded reductions of additional integrals, h(d) = C(d)*g(d).
//   P: auxiliary normalization prefactor, expressed as powers and Gamma factors.
// P is not necessarily the full physical phase-space prefactor. Constants
// independent of d cancel in its ratio. X_1 is supplied analytically by P.
//
// At each selected D, impose coefficientwise positivity of X_D(ep) and
// C(D-2*ep)*X_D(ep). The input normalization must justify this assumption;
// positivity at ep=0 alone is insufficient.
//
// Order unknowns by DRR dependencies and expansion order. Solve scalar stages
// directly and coupled blocks with SoPlex. Assign each inequality to the last
// stage containing one of its unknowns. Replacing completed stages by intervals
// loses correlations and can give wider bounds than a simultaneous solution.
// Arb encloses the analytic boundary; FLINT handles exact rational series,
// and rational certificates are used for the coupled-block bounds.
//
// See README.md for input syntax, example references, and command-line options.

#include <algorithm>
#include <cctype>
#include <charconv>
#include <chrono>
#include <cmath>
#include <filesystem>
#include <flint/arb.h>
#include <flint/arb_poly.h>
#include <flint/fmpq.h>
#include <flint/fmpq_mat.h>
#include <flint/fmpq_poly.h>
#include <flint/fmpz_mpoly_q.h>
#include <flint/fmpz_poly_q.h>
#include <fstream>
#include <functional>
#include <getopt.h>
#include <iostream>
#include <limits>
#include <regex>
#include <set>
#include <soplex.h>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>
namespace fs = std::filesystem;

// ========================================================================
// 1. Prefactor input and Arb evaluation
// ========================================================================

// P file records (after the "prefactor 1" header):
// power BASE A B : BASE^(A*d+B), BASE=positive rational, Pi, or E.
// gamma A B N   : Gamma(A*d+B)^N, 2*A integer, N integer.
namespace prefactor {
struct Rational {
  fmpq_t v;
  Rational() { fmpq_init(v); }
  explicit Rational(const std::string &text) : Rational() {
    // Canonicalise only after rejecting a zero denominator.
    if (fmpq_set_str(v, text.c_str(), 10) != 0 || fmpz_is_zero(fmpq_denref(v)))
      throw std::runtime_error("expected exact rational, got '" + text + "'");
    fmpq_canonicalise(v);
  }
  Rational(const Rational &x) : Rational() { fmpq_set(v, x.v); }
  Rational(Rational &&x) noexcept : Rational() { fmpq_swap(v, x.v); }
  Rational &operator=(Rational x) {
    fmpq_swap(v, x.v);
    return *this;
  }
  ~Rational() { fmpq_clear(v); }
  std::string str() const {
    char *p = fmpq_get_str(nullptr, 10, v);
    std::string s(p);
    flint_free(p);
    return s;
  }
};
struct Real {
  arb_t v;
  Real() { arb_init(v); }
  ~Real() { arb_clear(v); }
  Real(const Real &) = delete;
};
struct Series {
  arb_poly_t v;
  Series() { arb_poly_init(v); }
  ~Series() { arb_poly_clear(v); }
  Series(const Series &) = delete;
};
struct Power {
  std::string base;
  Rational a, b;
};
struct Gamma {
  long step, power;
  Rational a, b;
};
struct Prefactor {
  std::vector<Power> powers;
  std::vector<Gamma> gammas;
  static Prefactor file(const std::string &path) {
    std::ifstream in(path);
    if (!in)
      throw std::runtime_error("cannot read prefactor " + path);
    Prefactor d;
    std::string line;
    size_t lineno = 0;
    bool header = false;
    while (std::getline(in, line)) {
      ++lineno;
      std::istringstream row(line.substr(0, line.find('#')));
      std::string kind, x, y, z, extra;
      if (!(row >> kind))
        continue;
      try {
        if (!header) {
          if (kind != "prefactor" || !(row >> x) || x != "1" || (row >> extra))
            throw std::runtime_error("first record must be 'prefactor 1'");
          header = true;
          continue;
        }
        if (!(row >> x >> y >> z) || (row >> extra) || (kind != "power" && kind != "gamma"))
          throw std::runtime_error(
              "expected 'power BASE SLOPE OFFSET' or 'gamma SLOPE OFFSET INTEGER_POWER'");
        if (kind == "power") {
          if (x != "Pi" && x != "E" && fmpq_sgn(Rational(x).v) <= 0)
            throw std::runtime_error("power base must be positive");
          d.powers.push_back({x, Rational(y), Rational(z)});
          continue;
        }
        Rational a = Rational(x), b = Rational(y), n = Rational(z), step;
        fmpq_mul_si(step.v, a.v, 2);
        if (!fmpz_is_one(fmpq_denref(step.v)) || !fmpz_fits_si(fmpq_numref(step.v)))
          throw std::runtime_error("Gamma slope must be a half-integer");
        if (!fmpz_is_one(fmpq_denref(n.v)) || !fmpz_fits_si(fmpq_numref(n.v)))
          throw std::runtime_error("Gamma power must be an integer");
        long st = fmpz_get_si(fmpq_numref(step.v)), pw = fmpz_get_si(fmpq_numref(n.v));
        if (st < -10000 || st > 10000 || pw < -10000 || pw > 10000)
          throw std::runtime_error("Gamma slope/power exceeds limit");
        if (pw)
          d.gammas.push_back({st, pw, a, b});
      } catch (const std::exception &e) {
        throw std::runtime_error(path + ":" + std::to_string(lineno) + ": " + e.what());
      }
    }
    if (!header)
      throw std::runtime_error(path + ": missing prefactor 1 header");
    return d;
  }
  // Mathematica expression for the run summary and analytic X1 export.
  std::string expression(const std::string &variable = "d") const {
    std::string s = "1";
    for (const auto &p : powers)
      s += "*(" + p.base + ")^((" + p.a.str() + ")*(" + variable + ")+(" + p.b.str() + "))";
    for (const auto &g : gammas)
      s += "*Gamma[(" + g.a.str() + ")*(" + variable + ")+(" + g.b.str() + ")]^(" +
           std::to_string(g.power) + ")";
    return s;
  }
  // Expand P(D-2*ep) with Arb enclosures; boundary_intervals forms the ratio.
  // Sum logarithms of the factors, then exponentiate the truncated series.
  void series(arb_poly_t out, slong dimension, slong length, slong precision) const {
    Series logp, arg, term;
    Real base, value;
    Rational q;
    auto affine = [&](const Rational &a, const Rational &b) {
      arb_poly_zero(arg.v);
      fmpq_mul_si(q.v, a.v, dimension);
      fmpq_add(q.v, q.v, b.v);
      arb_set_fmpq(value.v, q.v, precision);
      arb_poly_set_coeff_arb(arg.v, 0, value.v);
      fmpq_mul_si(q.v, a.v, -2);
      arb_set_fmpq(value.v, q.v, precision);
      arb_poly_set_coeff_arb(arg.v, 1, value.v);
    };
    for (const auto &p : powers) {
      if (p.base == "E")
        arb_one(base.v);
      else {
        if (p.base == "Pi")
          arb_const_pi(base.v, precision);
        else {
          Rational b = Rational(p.base);
          arb_set_fmpq(base.v, b.v, precision);
        }
        arb_log(base.v, base.v, precision);
      }
      affine(p.a, p.b);
      arb_poly_scalar_mul(term.v, arg.v, base.v, precision);
      arb_poly_add(logp.v, logp.v, term.v, precision);
    }
    for (const auto &g : gammas) {
      affine(g.a, g.b);
      arb_poly_get_coeff_arb(value.v, arg.v, 0);
      if (!arb_is_positive(value.v))
        throw std::runtime_error("prefactor requires positive Gamma arguments at reference D");
      arb_poly_lgamma_series(term.v, arg.v, length, precision);
      arb_poly_scalar_mul_si(term.v, term.v, g.power, precision);
      arb_poly_add(logp.v, logp.v, term.v, precision);
    }
    arb_poly_exp_series(out, logp.v, length, precision);
  }
  // Rational part of R(d)=P(d+2)/P(d), obtained by Gamma recurrence.
  // Power records contribute only d-independent factors to R; these cancel
  // in the normalized correction R(D-2*ep)/R(D).
  void shift_ratio(fmpz_poly_q_t out) const {
    fmpz_poly_q_one(out);
    fmpz_poly_q_t factor;
    fmpz_poly_q_init(factor);
    fmpz_t den, constant, slope;
    fmpz_init(den);
    fmpz_init(constant);
    fmpz_init(slope);
    for (const auto &g : gammas) {
      const long n = g.step >= 0 ? g.step : -g.step;
      for (long k = 0; k < n; ++k) {
        const long j = g.step >= 0 ? k : -k - 1;
        fmpz_poly_q_zero(factor);
        fmpz_mul_ui(den, fmpq_denref(g.b.v), 2);
        fmpz_mul_si(slope, fmpq_denref(g.b.v), g.step);
        fmpz_mul_ui(constant, fmpq_numref(g.b.v), 2);
        fmpz_addmul_si(constant, den, j);
        fmpz_poly_set_coeff_fmpz(fmpz_poly_q_numref(factor), 0, constant);
        fmpz_poly_set_coeff_fmpz(fmpz_poly_q_numref(factor), 1, slope);
        fmpz_poly_set_fmpz(fmpz_poly_q_denref(factor), den);
        fmpz_poly_q_canonicalise(factor);
        fmpz_poly_q_pow(factor, factor, g.power >= 0 ? g.power : -g.power);
        if ((g.power > 0) == (g.step > 0))
          fmpz_poly_q_mul(out, out, factor);
        else
          fmpz_poly_q_div(out, out, factor);
      }
    }
    fmpz_clear(den);
    fmpz_clear(constant);
    fmpz_clear(slope);
    fmpz_poly_q_clear(factor);
  }
};
} // namespace prefactor

// ========================================================================
// 2. Exact matrix reader, series storage, and convolution
// ========================================================================

struct RationalFunction {
  fmpz_poly_q_t v;
  RationalFunction() { fmpz_poly_q_init(v); }
  RationalFunction(const RationalFunction &o) : RationalFunction() { fmpz_poly_q_set(v, o.v); }
  RationalFunction(RationalFunction &&o) noexcept : RationalFunction() { fmpz_poly_q_swap(v, o.v); }
  RationalFunction &operator=(RationalFunction o) {
    fmpz_poly_q_swap(v, o.v);
    return *this;
  }
  ~RationalFunction() { fmpz_poly_q_clear(v); }
};
struct MatrixEntry {
  slong row, col;
  RationalFunction value;
};
struct SymbolicMatrix {
  slong rows = 0, cols = 0;
  std::vector<MatrixEntry> entries;
};

// Matrix structure is read here; FLINT parses each rational expression in d.
class MatrixReader {
  std::string text, name;
  size_t pos = 0;
  fmpz_mpoly_ctx_t context;

  bool take(char c) {
    if (pos < text.size() && text[pos] == c) {
      ++pos;
      return true;
    }
    return false;
  }
  [[noreturn]] void fail(const std::string &why) const {
    throw std::runtime_error(name + ": normalized byte " + std::to_string(pos + 1) + ": " + why);
  }
  void expect(char c) {
    if (!take(c))
      fail(std::string("expected '") + c + "'");
  }
  RationalFunction element() {
    const size_t end = text.find_first_of(",{}", pos);
    std::string expression = text.substr(pos, end == std::string::npos ? end : end - pos);
    // FLINT expects d^-2 or d^2, rather than d^(-2) or d^(+2).
    static const std::regex parenthesized_power(R"(\^\(([+-]?[0-9]+)\))"), plus_power(R"(\^\+)");
    expression = std::regex_replace(expression, parenthesized_power, "^$1");
    expression = std::regex_replace(expression, plus_power, "^");
    if (expression.empty())
      fail("empty matrix element");
    const char *variables[] = {"d"};
    RationalFunction result;
    fmpz_mpoly_q_t value;
    fmpz_mpoly_q_init(value, context);
    // The pretty reader accepts algebraic expressions; fmpz_poly_q_set_str
    // instead expects FLINT's coefficient-list serialization.
    const int status = fmpz_mpoly_q_set_str_pretty(value, expression.c_str(), variables, context);
    bool converted = false;
    if (status == 0)
      converted = fmpz_mpoly_get_fmpz_poly(fmpz_poly_q_numref(result.v), fmpz_mpoly_q_numref(value),
                                           0, context) &&
                  fmpz_mpoly_get_fmpz_poly(fmpz_poly_q_denref(result.v), fmpz_mpoly_q_denref(value),
                                           0, context);
    fmpz_mpoly_q_clear(value, context);
    if (!converted || fmpz_poly_is_zero(fmpz_poly_q_denref(result.v)))
      fail("invalid rational expression in d");
    fmpz_poly_q_canonicalise(result.v);
    pos = end == std::string::npos ? text.size() : end;
    return result;
  }

public:
  explicit MatrixReader(const fs::path &path) : name(path.string()) {
    std::ifstream in(path);
    if (!in)
      throw std::runtime_error("cannot read " + name);
    std::ostringstream buffer;
    buffer << in.rdbuf();
    const std::string source = buffer.str();
    // Remove whitespace and Mathematica continuations, including within integers.
    static const std::regex formatting(R"(\\\r?\n|\s+)");
    text = std::regex_replace(source, formatting, "");
    fmpz_mpoly_ctx_init(context, 1, ORD_LEX);
  }
  ~MatrixReader() { fmpz_mpoly_ctx_clear(context); }
  MatrixReader(const MatrixReader &) = delete;
  MatrixReader &operator=(const MatrixReader &) = delete;

  SymbolicMatrix matrix() {
    SymbolicMatrix m;
    expect('{');
    do {
      expect('{');
      slong col = 0;
      do {
        auto a = element();
        if (!fmpz_poly_q_is_zero(a.v))
          m.entries.push_back({m.rows, col, std::move(a)});
        ++col;
      } while (take(','));
      expect('}');
      if (m.rows && col != m.cols)
        fail("ragged matrix");
      m.cols = col;
      ++m.rows;
    } while (take(','));
    expect('}');
    if (pos != text.size())
      fail("trailing input");
    return m;
  }
};
struct Matrix {
  fmpq_mat_t v;
  Matrix(slong rows, slong cols) { fmpq_mat_init(v, rows, cols); }
  Matrix(const Matrix &o) { fmpq_mat_init_set(v, o.v); }
  Matrix(Matrix &&o) noexcept : Matrix(0, 0) { fmpq_mat_swap(v, o.v); }
  Matrix &operator=(Matrix o) {
    fmpq_mat_swap(v, o.v);
    return *this;
  }
  ~Matrix() { fmpq_mat_clear(v); }
};

using MatrixSeries = std::vector<Matrix>;
MatrixSeries multiply(const MatrixSeries &a, const MatrixSeries &b) {

  if (a.empty() || a.size() != b.size() || fmpq_mat_ncols(a[0].v) != fmpq_mat_nrows(b[0].v))
    throw std::runtime_error("incompatible series product");

  slong rows = fmpq_mat_nrows(a[0].v), cols = fmpq_mat_ncols(b[0].v);
  MatrixSeries out;
  Matrix tmp(rows, cols);
  for (size_t n = 0; n < a.size(); ++n) {
    out.emplace_back(rows, cols);
    for (size_t k = 0; k <= n; ++k) {
      fmpq_mat_mul(tmp.v, a[k].v, b[n - k].v);
      fmpq_mat_add(out.back().v, out.back().v, tmp.v);
    }
  }
  return out;
}

// ========================================================================
// 3. Expand at d=D-2*ep and normalize the DRR
// ========================================================================

struct Polynomial {
  fmpq_poly_t v;
  Polynomial() { fmpq_poly_init(v); }
  ~Polynomial() { fmpq_poly_clear(v); }
  Polynomial(const Polynomial &) = delete;
};
// Expand a rational function at d=D-2*ep. Return false for a pole at D.
bool expand_rational(fmpq_poly_t out, const RationalFunction &function, long dimension, int order) {
  Polynomial numerator, denominator, substitution;
  fmpq_poly_set_coeff_si(substitution.v, 0, dimension);
  fmpq_poly_set_coeff_si(substitution.v, 1, -2);
  fmpq_poly_set_fmpz_poly(numerator.v, fmpz_poly_q_numref(function.v));
  fmpq_poly_set_fmpz_poly(denominator.v, fmpz_poly_q_denref(function.v));
  fmpq_poly_compose(numerator.v, numerator.v, substitution.v);
  fmpq_poly_compose(denominator.v, denominator.v, substitution.v);
  prefactor::Rational constant;
  fmpq_poly_get_coeff_fmpq(constant.v, denominator.v, 0);
  if (fmpq_is_zero(constant.v))
    return false;
  fmpq_poly_truncate(numerator.v, order + 1);
  fmpq_poly_truncate(denominator.v, order + 1);
  fmpq_poly_div_series(out, numerator.v, denominator.v, order + 1);
  return true;
}

MatrixSeries expand_at(const SymbolicMatrix &matrix, long dimension, int order,
                       const std::string &label) {
  MatrixSeries result;
  for (int k = 0; k <= order; ++k)
    result.emplace_back(matrix.rows, matrix.cols);
  Polynomial expansion;
  for (const auto &entry : matrix.entries) {
    if (!expand_rational(expansion.v, entry.value, dimension, order))
      throw std::runtime_error("pole in " + label + " at D=" + std::to_string(dimension) +
                               ", row=" + std::to_string(entry.row + 1) +
                               ", column=" + std::to_string(entry.col + 1));
    for (int k = 0; k <= order; ++k)
      fmpq_poly_get_coeff_fmpq(fmpq_mat_entry(result[k].v, entry.row, entry.col), expansion.v, k);
  }
  return result;
}

// X_{D+2}(ep) = [R(D-2*ep)/R(D)] M(D-2*ep) X_D(ep),
// where R(d)=P(d+2)/P(d). This function expands the scalar correction.
MatrixSeries correction(const RationalFunction &ratio, long dimension, int order) {
  Polynomial expansion;
  prefactor::Rational constant;
  if (!expand_rational(expansion.v, ratio, dimension, order))
    throw std::runtime_error("singular normalization ratio at D=" + std::to_string(dimension));
  fmpq_poly_get_coeff_fmpq(constant.v, expansion.v, 0);
  if (fmpq_is_zero(constant.v))
    throw std::runtime_error("singular normalization ratio at D=" + std::to_string(dimension));
  fmpq_poly_scalar_div_fmpq(expansion.v, expansion.v, constant.v);
  MatrixSeries result;
  for (int k = 0; k <= order; ++k) {
    result.emplace_back(1, 1);
    fmpq_poly_get_coeff_fmpq(fmpq_mat_entry(result.back().v, 0, 0), expansion.v, k);
  }
  return result;
}
MatrixSeries scalar_product(const MatrixSeries &scalar, const MatrixSeries &matrix) {
  MatrixSeries result;
  Matrix term(fmpq_mat_nrows(matrix[0].v), fmpq_mat_ncols(matrix[0].v));
  for (size_t n = 0; n < matrix.size(); ++n) {
    result.emplace_back(fmpq_mat_nrows(term.v), fmpq_mat_ncols(term.v));
    for (size_t k = 0; k <= n; ++k) {
      fmpq_mat_scalar_mul_fmpq(term.v, matrix[n - k].v, fmpq_mat_entry(scalar[k].v, 0, 0));
      fmpq_mat_add(result.back().v, result.back().v, term.v);
    }
  }
  return result;
}

// Compute X1(ep) = P(reference - 2*ep) / P(reference).
// normalization is the prefactor read from P; order is the highest ep power,
// and digits is the requested numerical precision in decimal digits.
// Arb encloses each coefficient in an interval containing its exact value.
// Convert that enclosure to exact rational endpoints lo and hi, so that
// lo <= [ep^k] X1(ep) <= hi. A rounded midpoint would discard uncertainty
// and could invalidate subsequent bounds. The ep^0 coefficient is exactly 1.
// Consumer is any callable (typically a lambda). For each coefficient, call
// consume(k, lo.v, hi.v, coefficient.v), passing its order, rational endpoints,
// and Arb enclosure. The caller stores copies of the bounds for X1; the
// passed FLINT/Arb objects are temporary and must not be retained by reference.
template <class Consumer>
void boundary_intervals(const prefactor::Prefactor &normalization, long reference, int order,
                        long digits, Consumer consume) {
  prefactor::Series p, normalized;
  prefactor::Real p0, coefficient;
  slong target = static_cast<slong>(std::ceil(digits * std::log2(10.0))) + 8,
        precision = target + 80;
  bool success = false;
  for (int attempt = 0; attempt < 8; ++attempt) {
    normalization.series(p.v, reference, order + 1, precision);
    arb_poly_get_coeff_arb(p0.v, p.v, 0);
    if (!arb_is_positive(p0.v))
      throw std::runtime_error("P(reference) must be positive");
    arb_poly_scalar_div(normalized.v, p.v, p0.v, precision);
    arb_poly_set_coeff_si(normalized.v, 0, 1); // Identically one, no uncertainty.
    success = true;
    for (int k = 0; k <= order; ++k) {
      arb_poly_get_coeff_arb(coefficient.v, normalized.v, k);
      if (!arb_is_finite(coefficient.v) ||
          (!arb_is_zero(coefficient.v) && arb_rel_accuracy_bits(coefficient.v) < target))
        success = false;
    }
    if (success)
      break;
    precision *= 2;
  }
  if (!success)
    throw std::runtime_error("insufficient boundary precision");
  fmpz_t low, high, exponent;
  fmpz_init(low);
  fmpz_init(high);
  fmpz_init(exponent);
  prefactor::Rational lo, hi;
  for (int k = 0; k <= order; ++k) {
    arb_poly_get_coeff_arb(coefficient.v, normalized.v, k);
    arb_get_interval_fmpz_2exp(low, high, exponent, coefficient.v);
    fmpq_set_fmpz(lo.v, low);
    fmpq_set_fmpz(hi.v, high);
    long e = fmpz_get_si(exponent);
    if (e >= 0) {
      fmpq_mul_2exp(lo.v, lo.v, e);
      fmpq_mul_2exp(hi.v, hi.v, e);
    } else {
      fmpq_div_2exp(lo.v, lo.v, -e);
      fmpq_div_2exp(hi.v, hi.v, -e);
    }
    consume(k, lo.v, hi.v, coefficient.v);
  }
  fmpz_clear(low);
  fmpz_clear(high);
  fmpz_clear(exponent);
}

// ========================================================================
// 4. Coupled-block SoPlex interface and exact certificates
// ========================================================================

namespace exact_lp {
using Real = boost::multiprecision::number<boost::multiprecision::mpfr_float_backend<0>,
                                           boost::multiprecision::et_off>;
using Solver = soplex::SoPlexBase<Real>;
using SolverStatus = soplex::SPxSolverBase<Real>;
enum class Status { Optimal, Unbounded, Infeasible, Unresolved };
const char *status_name(Status status) {
  switch (status) {
  case Status::Optimal:
    return "certified_optimal";
  case Status::Unbounded:
    return "certified_unbounded";
  case Status::Infeasible:
    return "certified_infeasible";
  case Status::Unresolved:
    return "unresolved";
  }
  return "unresolved";
}
struct Result {
  Status status = Status::Unresolved;
  soplex::Rational value = 0;
  int solver_status = SolverStatus::UNKNOWN;
  std::string description() const {
    if (status != Status::Unresolved)
      return status_name(status);
    const char *reason = "uncertified result";
    switch (solver_status) {
    case SolverStatus::ABORT_TIME:
      reason = "time limit reached";
      break;
    case SolverStatus::ABORT_ITER:
      reason = "iteration limit reached";
      break;
    case SolverStatus::ABORT_VALUE:
      reason = "objective limit reached";
      break;
    case SolverStatus::ABORT_CYCLING:
      reason = "cycling detected";
      break;
    case SolverStatus::SINGULAR:
      reason = "singular basis";
      break;
    case SolverStatus::ERROR:
      reason = "solver error";
      break;
    }
    return std::string("unresolved: ") + reason + " (SoPlex status " +
           std::to_string(solver_status) + ")";
  }
};
class Model {
  Solver solver;
  const int columns;
  std::vector<std::vector<soplex::Rational>> A;
  std::vector<soplex::Rational> b;
  int previous_objective = -1;
  std::vector<soplex::Rational> feasible_point;
  std::vector<soplex::Rational> row_scales;
  static soplex::Rational dot(const std::vector<soplex::Rational> &a,
                              const std::vector<soplex::Rational> &b) {
    soplex::Rational v = 0;
    for (size_t j = 0; j < a.size(); ++j)
      v += a[j] * b[j];
    return v;
  }
  bool feasible(const std::vector<soplex::Rational> &x) const {
    for (size_t i = 0; i < A.size(); ++i)
      if (dot(A[i], x) < b[i])
        return false;
    return true;
  }
  static std::vector<soplex::Rational> copy(const soplex::VectorRational &x) {
    std::vector<soplex::Rational> out;
    for (int i = 0; i < x.dim(); ++i)
      out.push_back(x[i]);
    return out;
  }

  void unscale_dual(std::vector<soplex::Rational> &dual) const {
    for (size_t i = 0; i < dual.size(); ++i)
      dual[i] /= row_scales[i];
  }
  void verify_optimal(const std::vector<soplex::Rational> &primal,
                      const std::vector<soplex::Rational> &dual, int column, int sign) const {
    if (!feasible(primal))
      throw std::runtime_error("exact primal certificate failed");
    std::vector<soplex::Rational> stationarity(columns, soplex::Rational(0));
    soplex::Rational dual_value = 0;
    for (size_t i = 0; i < A.size(); ++i) {
      if (dual[i] < 0)
        throw std::runtime_error("negative dual multiplier");
      dual_value += dual[i] * b[i];
      for (int j = 0; j < columns; ++j)
        stationarity[j] += dual[i] * A[i][j];
    }
    for (int j = 0; j < columns; ++j)
      if (stationarity[j] != (j == column ? soplex::Rational(sign) : soplex::Rational(0)))
        throw std::runtime_error("exact dual certificate failed");
    const soplex::Rational primal_value =
        column < 0 ? soplex::Rational(0) : soplex::Rational(sign) * primal[column];
    if (primal_value != dual_value)
      throw std::runtime_error("nonzero exact primal-dual gap");
  }
  void verify_unbounded(const std::vector<soplex::Rational> &ray, int column, int sign) const {
    // feasible_point was certified by an earlier solve and cleared on any row addition.
    for (const auto &row : A)
      if (dot(row, ray) < 0)
        throw std::runtime_error("invalid unbounded ray");
    if (column < 0 || soplex::Rational(sign) * ray[column] >= 0)
      throw std::runtime_error("ray does not improve objective");
  }
  bool valid_infeasibility(const std::vector<soplex::Rational> &dual) const {
    soplex::Rational value = 0;
    std::vector<soplex::Rational> zero(columns, soplex::Rational(0));
    for (size_t i = 0; i < A.size(); ++i) {
      if (dual[i] < 0)
        return false;
      value += dual[i] * b[i];
      for (int j = 0; j < columns; ++j)
        zero[j] += dual[i] * A[i][j];
    }
    for (const auto &v : zero)
      if (v != 0)
        return false;
    return value > 0;
  }

public:
  explicit Model(int n, double seconds = 60) : columns(n) {
    if (n < 2)
      throw std::runtime_error("SoPlex is only used for coupled blocks");
    solver.setIntParam(Solver::SYNCMODE, Solver::SYNCMODE_AUTO);
    solver.setIntParam(Solver::SOLVEMODE, Solver::SOLVEMODE_RATIONAL);
    solver.setIntParam(Solver::OBJSENSE, Solver::OBJSENSE_MINIMIZE);
    solver.setIntParam(Solver::SIMPLIFIER, Solver::SIMPLIFIER_OFF);
    solver.setIntParam(Solver::VERBOSITY, Solver::VERBOSITY_ERROR);
    solver.setBoolParam(Solver::RATFAC, true);
    solver.setBoolParam(Solver::RATREC, true);
    // Zero requested rational tolerances: do not accept a merely tiny residual.
    solver.setRealParam(Solver::FEASTOL, 0.0);
    solver.setRealParam(Solver::OPTTOL, 0.0);
    solver.setRealParam(Solver::TIMELIMIT, seconds);
    soplex::DSVectorRational empty;
    for (int j = 0; j < n; ++j)
      solver.addColRational(soplex::LPColRational(soplex::Rational(0), empty,
                                                  soplex::Rational(soplex::infinity),
                                                  soplex::Rational(-soplex::infinity)));
  }
  void add_row(std::vector<soplex::Rational> row, soplex::Rational rhs) {
    if (static_cast<int>(row.size()) != columns)
      throw std::runtime_error("LP row width mismatch");
    // Keep the original model for certification, but scale each solver row
    // to magnitude <=1. Large-D rational RHS values must never be confused
    // with SoPlex's finite infinity sentinel. Scale duals back on retrieval.
    soplex::Rational scale = abs(rhs);
    for (const auto &value : row)
      if (abs(value) > scale)
        scale = abs(value);
    if (scale == 0)
      scale = 1;
    {
      soplex::DSVectorRational sparse;
      for (int j = 0; j < columns; ++j)
        if (row[j] != 0)
          sparse.add(j, soplex::Rational(row[j] / scale));
      solver.addRowRational(soplex::LPRowRational(soplex::Rational(rhs / scale), sparse,
                                                  soplex::Rational(soplex::infinity)));
    }
    row_scales.push_back(scale);
    A.push_back(std::move(row));
    b.push_back(std::move(rhs));
    feasible_point.clear();
  }
  // column=-1 performs feasibility only. Otherwise minimize sign*x[column].
  // sign=+1 gives a lower bound; sign=-1 gives an upper bound.
  Result optimize(int column = -1, int sign = 1) {
    if (column < -1 || column >= columns || (sign != 1 && sign != -1))
      throw std::runtime_error("invalid objective");
    if (previous_objective >= 0)
      solver.changeObjRational(previous_objective, soplex::Rational(0));
    if (column >= 0)
      solver.changeObjRational(column, soplex::Rational(sign));
    previous_objective = column;
    const auto status = solver.optimize();
    if (status == SolverStatus::OPTIMAL) {
      soplex::VectorRational p(columns), y(A.size());
      if (!solver.getPrimalRational(p) || !solver.getDualRational(y))
        throw std::runtime_error("missing rational solution");
      auto primal = copy(p), dual = copy(y);
      unscale_dual(dual);
      verify_optimal(primal, dual, column, sign);
      const soplex::Rational value = column < 0 ? soplex::Rational(0) : primal[column];
      feasible_point = std::move(primal);
      return {Status::Optimal, value};
    }
    if (status == SolverStatus::UNBOUNDED) {
      soplex::VectorRational r(columns);
      if (feasible_point.empty() || !solver.getPrimalRayRational(r))
        throw std::runtime_error("unbounded status without feasible point and rational ray");
      const auto ray = copy(r);
      verify_unbounded(ray, column, sign);
      return {Status::Unbounded, soplex::Rational(0)};
    }
    if (status == SolverStatus::INFEASIBLE) {
      soplex::VectorRational y(A.size());
      if (!solver.getDualFarkasRational(y))
        throw std::runtime_error("infeasible status without rational Farkas certificate");
      auto dual = copy(y);
      unscale_dual(dual);
      if (!valid_infeasibility(dual)) {
        for (auto &v : dual)
          v = -v;
        if (!valid_infeasibility(dual))
          throw std::runtime_error("invalid exact infeasibility certificate");
      }
      return {Status::Infeasible, soplex::Rational(0)};
    }
    return {Status::Unresolved, soplex::Rational(0), static_cast<int>(status)};
  }
};

soplex::Rational from_flint(const fmpq_t x) {
  soplex::Rational q;
  fmpq_get_mpq(q.backend().data(), x);
  return q;
}
std::string decimal(const soplex::Rational &q) {
  prefactor::Rational f;
  fmpq_set_mpq(f.v, q.backend().data());
  prefactor::Real x;
  arb_set_fmpq(x.v, f.v, 200);
  char *text = arb_get_str(x.v, 30, ARB_STR_NO_RADIUS);
  std::string result(text);
  flint_free(text);
  return result;
}
} // namespace exact_lp

// ========================================================================
// 5. Dependency ordering and conservative interval projection
// ========================================================================

struct KnownInterval {
  bool known = false;
  soplex::Rational lower = 0, upper = 0;
};
struct ProblemData {
  int columns;
  std::vector<std::vector<soplex::Rational>> A;
  std::vector<soplex::Rational> b;
  std::vector<std::vector<int>> support;
  explicit ProblemData(int n) : columns(n) {}
  void add_row(std::vector<soplex::Rational> row, soplex::Rational rhs) {
    if (static_cast<int>(row.size()) != columns)
      throw std::runtime_error("row width mismatch");
    support.emplace_back();
    for (int j = 0; j < columns; ++j)
      if (row[j] != 0) {
        support.back().push_back(j);
      }
    A.push_back(std::move(row));
    b.push_back(std::move(rhs));
  }
};

// Source -> destination edges come from exact symbolic matrix entries, not IDs.
// Strongly connected master coefficient nodes form indivisible solve blocks.
std::vector<std::vector<int>> dependency_blocks(const std::vector<std::set<int>> &edges,
                                                const std::vector<std::pair<int, int>> &variables,
                                                const std::vector<KnownInterval> &known) {
  int n = variables.size();
  std::vector<int> index(n, -1), low(n), stack, component(n, -1);
  std::vector<bool> on_stack(n, false);
  std::vector<std::vector<int>> groups;
  int serial = 0;
  std::function<void(int)> visit = [&](int v) {
    index[v] = low[v] = serial++;
    stack.push_back(v);
    on_stack[v] = true;
    for (int w : edges[v]) {
      if (index[w] < 0) {
        visit(w);
        low[v] = std::min(low[v], low[w]);
      } else if (on_stack[w])
        low[v] = std::min(low[v], index[w]);
    }
    if (low[v] == index[v]) {
      groups.emplace_back();
      while (true) {
        int w = stack.back();
        stack.pop_back();
        on_stack[w] = false;
        component[w] = groups.size() - 1;
        groups.back().push_back(w);
        if (w == v)
          break;
      }
    }
  };
  for (int v = 0; v < n; ++v)
    if (!known[v].known && index[v] < 0)
      visit(v);
  std::vector<std::set<int>> dag(groups.size());
  std::vector<int> indegree(groups.size(), 0);
  for (int v = 0; v < n; ++v)
    if (component[v] >= 0)
      for (int w : edges[v])
        if (component[v] != component[w] && dag[component[v]].insert(component[w]).second)
          ++indegree[component[w]];
  auto key = [&](int v) { return variables[v]; };
  for (auto &group : groups)
    std::sort(group.begin(), group.end(), [&](int a, int b) { return key(a) < key(b); });
  std::vector<std::vector<int>> ordered;
  std::set<int> ready;
  for (size_t c = 0; c < groups.size(); ++c)
    if (!indegree[c])
      ready.insert(c);
  while (!ready.empty()) {
    int c = *std::min_element(ready.begin(), ready.end(),
                              [&](int a, int b) { return key(groups[a][0]) < key(groups[b][0]); });
    ready.erase(c);
    ordered.push_back(groups[c]);
    for (int d : dag[c])
      if (--indegree[d] == 0)
        ready.insert(d);
  }
  if (ordered.size() != groups.size())
    throw std::runtime_error("condensation graph is not acyclic");
  return ordered;
}

// Stage 0 contains rows with only analytically known coefficients.
// Stage k+1 contains rows whose latest unknown belongs to blocks[k].
// Preserve source-row order within each stage; each row is assigned exactly once.
std::vector<std::vector<size_t>> equations_by_stage(const ProblemData &data,
                                                    const std::vector<std::vector<int>> &blocks,
                                                    const std::vector<KnownInterval> &known) {
  std::vector<int> stage(data.columns, -1);
  for (int j = 0; j < data.columns; ++j)
    if (known[j].known)
      stage[j] = 0;
  for (size_t k = 0; k < blocks.size(); ++k)
    for (int j : blocks[k])
      stage[j] = k + 1;
  std::vector<std::vector<size_t>> rows(blocks.size() + 1);
  for (size_t i = 0; i < data.A.size(); ++i) {
    int latest = 0;
    for (int j : data.support[i]) {
      if (stage[j] < 0)
        throw std::runtime_error("unknown missing from topological blocks");
      latest = std::max(latest, stage[j]);
    }
    rows[latest].push_back(i);
  }
  return rows;
}

// Eliminate only variables whose intervals have already been certified.
// For a*z + c*y >= b, y in [L,U], the necessary relaxed constraint is
// a*z >= b - max_{y in [L,U]} c*y. The MAX is essential: MIN would remove
// valid solutions. Separate intervals lose correlations, so bounds may widen.
struct ProjectedRow {
  std::vector<soplex::Rational> coefficients;
  soplex::Rational rhs;
};
std::vector<ProjectedRow> project_rows(const ProblemData &data,
                                       const std::vector<KnownInterval> &known,
                                       const std::vector<int> &active,
                                       const std::vector<size_t> &candidates) {
  std::vector<int> local(data.columns, -1);
  for (size_t k = 0; k < active.size(); ++k)
    local[active[k]] = k;
  std::vector<ProjectedRow> result;
  for (size_t i : candidates) {
    soplex::Rational rhs = data.b[i];
    std::vector<soplex::Rational> row(active.size(), soplex::Rational(0));
    bool nonzero = false;
    for (int j : data.support[i]) {
      const soplex::Rational &value = data.A[i][j];
      if (known[j].known)
        rhs -= value * (value > 0 ? known[j].upper : known[j].lower);
      else {
        if (local[j] < 0)
          throw std::runtime_error("row scheduled before its unknowns");
        row[local[j]] = value;
        nonzero = true;
      }
    }
    if (!nonzero) {
      if (rhs > 0)
        throw std::runtime_error("previous intervals contradict source row " +
                                 std::to_string(i + 1));
      continue;
    }
    result.push_back({std::move(row), rhs});
  }
  return result;
}

// One exact division per new scalar inequality. Retain extremal witnesses,
// then certify both final endpoints once, rather than rescanning for three
// separate objectives at every dimension. No floating-point optimizer is used.
struct ScalarBounds {
  bool has_lower = false, has_upper = false;
  soplex::Rational lower = 0, upper = 0;
  size_t lower_row = 0, upper_row = 0;
  bool solve(const std::vector<ProjectedRow> &rows) {
    for (size_t i = 0; i < rows.size(); ++i) {
      const soplex::Rational &a = rows[i].coefficients.at(0);
      const soplex::Rational &b = rows[i].rhs;
      if (a == 0) {
        if (b > 0)
          throw std::runtime_error("scalar constraints infeasible");
        continue;
      }
      soplex::Rational bound = b / a;
      if (a > 0 && (!has_lower || bound > lower)) {
        has_lower = true;
        lower = std::move(bound);
        lower_row = i;
      }
      if (a < 0 && (!has_upper || bound < upper)) {
        has_upper = true;
        upper = std::move(bound);
        upper_row = i;
      }
    }
    if (has_lower && has_upper && lower > upper)
      throw std::runtime_error("scalar constraints infeasible");
    if (!has_lower || !has_upper)
      return false;
    for (const auto &row : rows) {
      const soplex::Rational &a = row.coefficients[0];
      if (a * lower < row.rhs || a * upper < row.rhs)
        throw std::runtime_error("scalar endpoint certificate failed");
    }
    if (rows[lower_row].coefficients[0] <= 0 || rows[upper_row].coefficients[0] >= 0 ||
        rows[lower_row].coefficients[0] * lower != rows[lower_row].rhs ||
        rows[upper_row].coefficients[0] * upper != rows[upper_row].rhs)
      throw std::runtime_error("scalar extremal witness failed");
    return true;
  }
};

std::vector<std::set<int>> dependency_graph(const SymbolicMatrix &matrix,
                                            const RationalFunction &ratio, int order,
                                            const std::vector<KnownInterval> &known) {
  std::vector<std::set<int>> edges(matrix.cols * (order + 1));
  // The corrected recurrence is R(d)*M(d)/R(D); R(D) is constant in ep.
  // Symbolic derivatives identify possible dependencies at each expansion order.
  for (const auto &entry : matrix.entries) {
    RationalFunction derivative;
    fmpz_poly_q_mul(derivative.v, entry.value.v, ratio.v);
    for (int k = 0; k <= order; ++k) {
      if (fmpz_poly_q_is_zero(derivative.v))
        break;
      for (int n = k; n <= order; ++n) {
        int source = entry.col * (order + 1) + n - k, destination = entry.row * (order + 1) + n;
        if (source != destination && !known[source].known && !known[destination].known)
          edges[source].insert(destination);
      }
      fmpz_poly_q_derivative(derivative.v, derivative.v);
    }
  }
  return edges;
}

// ========================================================================
// 6. Solve each topological block; keep only its enclosing intervals
// ========================================================================

void solve_staged(const ProblemData &data, const std::vector<std::pair<int, int>> &variables,
                  std::vector<KnownInterval> &known, const std::vector<std::set<int>> &edges,
                  double seconds) {
  const auto blocks = dependency_blocks(edges, variables, known);
  const auto equations = equations_by_stage(data, blocks, known);
  project_rows(data, known, {}, equations[0]);
  size_t coupled = 0, solved = 0;
  for (const auto &block : blocks)
    if (block.size() > 1)
      ++coupled;
  std::cout << "\n"
            << data.A.size() << " inequalities; " << blocks.size() << " topological blocks ("
            << coupled << " coupled).\n";
  int previous_master = -1;
  auto commit = [&](int global, const soplex::Rational &lower, const soplex::Rational &upper) {
    known[global] = {true, lower, upper};
    ++solved;
    const auto [master, order] = variables[global];
    if (master != previous_master)
      std::cout << '\n';
    previous_master = master;
    const soplex::Rational middle = (lower + upper) / 2;

    std::cout << "X" << master << " ep^" << order << ": [" << exact_lp::decimal(lower) << ", "
              << exact_lp::decimal(upper) << "]  relative width="
              << (middle == 0 ? "NA" : exact_lp::decimal((upper - lower) / abs(middle)))
              << std::endl;
  };
  for (size_t stage = 0; stage < blocks.size(); ++stage) {
    const auto &block = blocks[stage];
    // Assigned rows contain this block and only earlier or analytic coefficients.
    const auto rows = project_rows(data, known, block, equations[stage + 1]);
    if (block.size() == 1) {
      ScalarBounds bounds;
      if (!bounds.solve(rows)) {
        const auto [i, k] = variables[block[0]];
        throw std::runtime_error("no two-sided bound for X" + std::to_string(i) + " ep^" +
                                 std::to_string(k) +
                                 "; supply more D points or additional positive integrals");
      }
      commit(block[0], bounds.lower, bounds.upper);
      continue;
    }
    // A genuine coupled block is a small LP. Accept only exact certificates.
    exact_lp::Model lp(block.size(), seconds);
    for (const auto &row : rows)
      lp.add_row(row.coefficients, row.rhs);
    const auto feasibility = lp.optimize();
    if (feasibility.status != exact_lp::Status::Optimal)
      throw std::runtime_error("coupled block has no certified feasible point: " +
                               feasibility.description());
    std::vector<soplex::Rational> lower, upper;
    for (size_t j = 0; j < block.size(); ++j) {
      const auto lo = lp.optimize(j, 1), hi = lp.optimize(j, -1);
      if (lo.status != exact_lp::Status::Optimal || hi.status != exact_lp::Status::Optimal)
        throw std::runtime_error(std::string("coupled block lacks certified finite bounds: ") +
                                 lo.description() + ", " + hi.description());
      lower.push_back(lo.value);
      upper.push_back(hi.value);
    }
    // Commit simultaneously: no interval projection within a coupled block.
    for (size_t j = 0; j < block.size(); ++j)
      commit(block[j], lower[j], upper[j]);
  }
  std::cout << "\nAll " << solved << " unknown coefficients bounded; X1 supplied analytically.\n"
            << std::flush;
}

// ========================================================================
// 7. Command line and complete in-memory calculation
// ========================================================================

struct Options {
  fs::path input, output;
  bool help = false, quiet = false;
  size_t dimref = 6, dimstart = 10, dimsteps = 3;
  size_t epord = 2, prec = 100, seconds = 60;
};

void print_help() {
  std::cout << R"(Usage: ps-pos-drr [options] INPUT_DIRECTORY

Bound ep-expansion coefficients using positivity and dimensional recurrence.
INPUT_DIRECTORY must contain M (DRR), C (additional integrals), and P (prefactor).
All integral signs must already be positive. The convention is d = D - 2*ep.

Options:
  -r, --dim-ref D       Reference dimension (default: 6)
  -s, --dim-start D     First positivity dimension (default: 10)
  -n, --dim-steps N     Number of positivity points, spaced by 2 (default: 3)
  -e, --epord N         Highest ep order, inclusive (default: 2)
  -o, --output FILE     Write the Mathematica X vector (optional; overwrites FILE)
  -p, --prec N          Working/boundary precision in decimal digits (default: 100)
  -t, --time-limit N    Seconds per coupled LP solve (default: 60)
  -q, --quiet           Hide progress messages; keep the summary and bounds
  -h, --help            Show this help

Dimensions must satisfy start >= reference and start-reference must be even.
Limits: dimensions 3..1000000; points 1..100000; ep order 0..100;
        precision 50..10000; time limit >= 1 second.
Precision controls numerical evaluation, not the width of the resulting bounds.
Options may appear before or after the directory. Use -- before a path
beginning with '-'. Bounds go to stdout; progress and errors go to stderr.
Without --output, no file is created. The output is {Dref, {X1, X2, ...}}, with analytic X1=P(Dref-2*ep)/P(Dref)
and the remaining entries as ep series
with Around[midpoint, radius] coefficients rounded to their uncertainty.
Load it in Mathematica with Get["X.wl"].

Examples (from the ps-pos-drr directory):
  ./ps-pos-drr ps5 --dim-ref 6 --dim-start 10 --dim-steps 3 --epord 2
  ./ps-pos-drr ggH --dim-ref 8 --dim-start 12 --dim-steps 3 --epord 2
  ./ps-pos-drr ggH -r 8 -s 12 -n 30 -e 2 -o X.wl --quiet

)";
}

Options options(int argc, char **argv) {
  Options o;
  if (argc == 1) {
    o.help = true;
    return o;
  }
  static const option long_options[] = {{"dim-ref", required_argument, nullptr, 'r'},
                                        {"dim-start", required_argument, nullptr, 's'},
                                        {"dim-steps", required_argument, nullptr, 'n'},
                                        {"epord", required_argument, nullptr, 'e'},
                                        {"output", required_argument, nullptr, 'o'},
                                        {"prec", required_argument, nullptr, 'p'},
                                        {"time-limit", required_argument, nullptr, 't'},
                                        {"quiet", no_argument, nullptr, 'q'},
                                        {"help", no_argument, nullptr, 'h'},
                                        {nullptr, 0, nullptr, 0}};
  auto input = [&](const char *path) {
    if (!o.input.empty())
      throw std::invalid_argument("provide exactly one input directory");
    o.input = path;
  };
  opterr = 0;
  int key;
  while ((key = getopt_long(argc, argv, "-:r:s:n:e:o:p:t:qh", long_options, nullptr)) != -1) {
    if (key == 1) {
      input(optarg);
      continue;
    }
    if (key == 'h') {
      o.help = true;
      continue;
    }
    if (key == 'q') {
      o.quiet = true;
      continue;
    }
    if (key == 'o') {
      if (!*optarg)
        throw std::invalid_argument("--output requires a filename");
      o.output = optarg;
      continue;
    }
    if (key == ':' || key == '?')
      throw std::invalid_argument(
          std::string(key == ':' ? "missing value for " : "unknown option ") + argv[optind - 1]);
    size_t *destination = nullptr;
    const char *name = nullptr;
    switch (key) {
    case 'r':
      destination = &o.dimref;
      name = "--dim-ref";
      break;
    case 's':
      destination = &o.dimstart;
      name = "--dim-start";
      break;
    case 'n':
      destination = &o.dimsteps;
      name = "--dim-steps";
      break;
    case 'e':
      destination = &o.epord;
      name = "--epord";
      break;
    case 'p':
      destination = &o.prec;
      name = "--prec";
      break;
    case 't':
      destination = &o.seconds;
      name = "--time-limit";
      break;
    }
    const std::string text = optarg;
    const auto parsed = std::from_chars(text.data(), text.data() + text.size(), *destination);
    if (parsed.ec != std::errc() || parsed.ptr != text.data() + text.size())
      throw std::invalid_argument(std::string(name) + " expects a non-negative integer; got '" +
                                  text + "'");
  }
  for (; optind < argc; ++optind)
    input(argv[optind]);
  if (o.help)
    return o;
  if (o.input.empty())
    throw std::invalid_argument("provide an input directory containing M, C, and P");
  if (o.dimref < 3 || o.dimref > 1000000)
    throw std::invalid_argument("--dim-ref must be between 3 and 1000000");
  if (o.dimstart < o.dimref || o.dimstart > 1000000)
    throw std::invalid_argument("--dim-start must be at least --dim-ref and at most 1000000");
  if ((o.dimstart - o.dimref) % 2)
    throw std::invalid_argument(
        "--dim-start and --dim-ref must differ by an even number (DRR step is 2)");
  if (o.dimsteps < 1 || o.dimsteps > 100000)
    throw std::invalid_argument("--dim-steps must be between 1 and 100000");
  if (o.dimstart + 2 * (o.dimsteps - 1) > 1000000)
    throw std::invalid_argument(
        "last positivity dimension exceeds 1000000; reduce --dim-start or --dim-steps");
  if (o.epord > 100)
    throw std::invalid_argument("--epord must be between 0 and 100");
  if (o.prec < 50 || o.prec > 10000)
    throw std::invalid_argument("--prec must be between 50 and 10000 decimal digits");
  if (o.seconds < 1 || o.seconds > static_cast<size_t>(std::numeric_limits<long>::max()))
    throw std::invalid_argument("--time-limit must be a positive integer fitting in a signed long");
  if (!fs::is_directory(o.input))
    throw std::invalid_argument("input directory does not exist: " + o.input.string());
  for (const char *name : {"M", "C", "P"})
    if (!fs::is_regular_file(o.input / name))
      throw std::invalid_argument("missing input file: " + (o.input / name).string());
  if (!o.output.empty()) {
    const auto parent = o.output.has_parent_path() ? o.output.parent_path() : fs::path(".");
    if (!fs::is_directory(parent))
      throw std::invalid_argument("output directory does not exist: " + parent.string());
    if (fs::exists(o.output)) {
      if (!fs::is_regular_file(o.output))
        throw std::invalid_argument("output must be a regular file: " + o.output.string());
      for (const char *name : {"M", "C", "P"})
        if (fs::equivalent(o.output, o.input / name))
          throw std::invalid_argument("output would overwrite input file: " + o.output.string());
    }
  }
  return o;
}

// Decimal export uses a common quantum for midpoint and radius. Retain three
// significant uncertainty digits and round the radius outward after centering.
soplex::Rational decimal_quantum(long exponent) {
  prefactor::Rational q;
  fmpq_one(q.v);
  if (exponent >= 0)
    fmpz_ui_pow_ui(fmpq_numref(q.v), 10, exponent);
  else
    fmpz_ui_pow_ui(fmpq_denref(q.v), 10, -exponent);
  return exact_lp::from_flint(q.v);
}

soplex::Rational round_integer(const soplex::Rational &value, bool upward) {
  prefactor::Rational q;
  fmpq_set_mpq(q.v, value.backend().data());
  if (upward)
    fmpz_cdiv_q(fmpq_numref(q.v), fmpq_numref(q.v), fmpq_denref(q.v));
  else
    fmpz_fdiv_q(fmpq_numref(q.v), fmpq_numref(q.v), fmpq_denref(q.v));
  fmpz_one(fmpq_denref(q.v));
  return exact_lp::from_flint(q.v);
}

// Explicit Mathematica precision avoids reducing accurate results to machine precision.
std::string mathematica_decimal(const soplex::Rational &units, long exponent) {
  if (units == 0)
    return "0";
  std::string digits = units.str(), sign;
  if (digits.front() == '-') {
    sign = "-";
    digits.erase(0, 1);
  }
  const long length = digits.size();
  const long point = length + exponent;
  if (point <= 0)
    digits = "0." + std::string(-point, '0') + digits;
  else if (point < length)
    digits.insert(point, ".");
  else
    digits += std::string(point - length, '0') + ".";
  return sign + digits + "`" + std::to_string(std::max(2L, length));
}

std::string mathematica_around(const KnownInterval &interval) {
  const soplex::Rational center = (interval.lower + interval.upper) / 2;
  const soplex::Rational radius = abs(interval.lower - interval.upper) / 2;
  if (radius == 0)
    return "Around[" + center.str() + ", 0]";
  prefactor::Rational r;
  fmpq_set_mpq(r.v, radius.backend().data());
  long exponent = static_cast<long>(fmpz_sizeinbase(fmpq_numref(r.v), 10)) -
                  static_cast<long>(fmpz_sizeinbase(fmpq_denref(r.v), 10));
  auto quantum = decimal_quantum(exponent);
  while (radius < quantum) {
    quantum /= 10;
    --exponent;
  }
  while (radius >= 10 * quantum) {
    quantum *= 10;
    ++exponent;
  }
  quantum /= 100;
  exponent -= 2;
  const auto midpoint_units = round_integer(center / quantum + soplex::Rational(1) / 2, false);
  const auto radius_units =
      round_integer((radius + abs(center - midpoint_units * quantum)) / quantum, true);
  return "Around[" + mathematica_decimal(midpoint_units, exponent) + ", " +
         mathematica_decimal(radius_units, exponent) + "]";
}

// Export only completed, checked results: analytic X1, then approximate X2,... .
void write_mathematica(const fs::path &path, const std::vector<KnownInterval> &known, size_t order,
                       const prefactor::Prefactor &normalization, size_t reference) {
  for (const auto &interval : known)
    if (!interval.known || interval.lower > interval.upper)
      throw std::runtime_error("cannot export incomplete or inconsistent bounds");
  std::ofstream out(path);
  if (!out)
    throw std::runtime_error("cannot write output file: " + path.string());
  out << "{" << reference << ",\n{\n";
  const size_t masters = known.size() / (order + 1);
  for (size_t i = 0; i < masters; ++i) {
    out << "  ";
    if (i == 0) {
      out << "(" << normalization.expression(std::to_string(reference) + "-2*ep") << ")/("
          << normalization.expression(std::to_string(reference)) << ")"
          << (masters > 1 ? ",\n" : "\n");
      continue;
    }
    for (size_t k = 0; k <= order; ++k) {
      const auto &interval = known[i * (order + 1) + k];
      if (k)
        out << " + ";
      out << mathematica_around(interval);
      if (k)
        out << "*ep^" << k;
    }
    out << " + O[ep]^" << order + 1 << (i + 1 < masters ? ",\n" : "\n");
  }
  out << "}\n}\n";
  out.close();
  if (!out)
    throw std::runtime_error("failed writing output file: " + path.string());
}

int main(int argc, char **argv) {
  try {
    const Options o = options(argc, argv);
    if (o.help) {
      print_help();
      return 0;
    }
    auto progress = [&](const std::string &message) {
      if (!o.quiet)
        std::cerr << message << '\n';
    };
    progress("Reading M, C, and P from " + o.input.string() + "...");

    // M advances g(d+2)=M(d)g(d); C expresses additional positive integrals
    // in the same basis. The first master is normalized to g1(d)=1.
    const auto m = MatrixReader(o.input / "M").matrix(), c = MatrixReader(o.input / "C").matrix();

    if (m.rows != m.cols || c.cols != m.cols)
      throw std::runtime_error("M must be square and C must have the same number of columns");
    bool unit = false;
    for (const auto &e : m.entries)
      if (e.row == 0) {
        if (e.col != 0 || !fmpz_poly_q_is_one(e.value.v))
          throw std::runtime_error("M first row must be {1,0,...,0}");
        unit = true;
      }
    if (!unit)
      throw std::runtime_error("M[1,1] must be 1");

    if (static_cast<size_t>(m.rows) > std::numeric_limits<int>::max() / (o.epord + 1))
      throw std::runtime_error("too many unknown coefficients; reduce --epord");

    const auto normalization = prefactor::Prefactor::file((o.input / "P").string());
    std::cout << "Input: " << o.input.string() << "\nM: " << m.rows << "x" << m.cols
              << "; C: " << c.rows << "x" << c.cols << "\nP(d)=" << normalization.expression()
              << "\nReference D=" << o.dimref << "; d=D-2*ep"
              << "\nPositivity: " << o.dimsteps << " point(s), D=" << o.dimstart << ".."
              << o.dimstart + 2 * (o.dimsteps - 1) << ", step 2"
              << "\nOrders: ep^0.." << o.epord << "; precision: " << o.prec << " digits"
              << "; coupled LP limit: " << o.seconds << " s/solve\n"
              << std::flush;

    // Unknowns are coefficients at the reference dimension. Flatten (master i,
    // ep order k) to i*(epord+1)+k; printed master labels are one-based.
    exact_lp::Real::default_precision(o.prec);
    const int size = m.rows * (o.epord + 1);
    std::vector<KnownInterval> known(size);
    std::vector<std::pair<int, int>> variables;
    for (int i = 0; i < m.rows; ++i)
      for (size_t k = 0; k <= o.epord; ++k)
        variables.push_back({i + 1, k});

    // X1(ep)=P(reference-2*ep)/P(reference) is known analytically. Keep its
    // rational enclosing intervals rather than treating rounded values as exact.
    progress("Evaluating the analytic X1 boundary...");
    boundary_intervals(normalization, o.dimref, o.epord, o.prec,
                       [&](int k, const fmpq_t lo, const fmpq_t hi, const arb_t) {
                         known[k] = {true, exact_lp::from_flint(lo), exact_lp::from_flint(hi)};
                       });

    // The X recurrence uses R(d)=P(d+2)/P(d). Dimension-independent factors
    // omitted by shift_ratio cancel in the correction R(D-2*ep)/R(D).
    RationalFunction ratio;
    normalization.shift_ratio(ratio.v);
    progress("Constructing the dependency graph...");
    // An edge connects a required RHS coefficient to the coefficient depending
    // on it. Analytically known coefficients do not need a solve stage.
    const auto edges = dependency_graph(m, ratio, o.epord, known);
    ProblemData data(size);
    // Each ep coefficient of mapping(ep)*X_reference(ep) must be nonnegative.
    // Convolution gives row[j,l]=mapping[k-l](i,j), with zero right-hand side.
    auto append = [&](const MatrixSeries &mapping) {
      for (slong i = 0; i < fmpq_mat_nrows(mapping[0].v); ++i)
        for (size_t k = 0; k <= o.epord; ++k) {
          std::vector<soplex::Rational> row(size, soplex::Rational(0));
          for (slong j = 0; j < m.rows; ++j)
            for (size_t l = 0; l <= k; ++l)
              row[j * (o.epord + 1) + l] =
                  exact_lp::from_flint(fmpq_mat_entry(mapping[k - l].v, i, j));
          data.add_row(std::move(row), soplex::Rational(0));
        }
    };
    // state maps reference coefficients to the current dimension. Initially
    // it is the identity series: no dimension shifts have been applied.
    MatrixSeries state;
    for (size_t k = 0; k <= o.epord; ++k)
      state.emplace_back(m.rows, m.cols);

    fmpq_mat_one(state[0].v);
    size_t current = o.dimref;
    for (size_t point = 0; point < o.dimsteps; ++point) {
      const size_t dimension = o.dimstart + 2 * point;
      progress("Building positivity point " + std::to_string(point + 1) + "/" +
               std::to_string(o.dimsteps) + " at D=" + std::to_string(dimension) + "...");
      auto last_report = std::chrono::steady_clock::now();
      while (current < dimension) {
        const auto step = scalar_product(correction(ratio, current, o.epord),
                                         expand_at(m, current, o.epord, "M"));
        // Left multiplication composes the next DRR step with all earlier
        // steps; series multiplication truncates at the requested ep order.
        state = multiply(step, state);
        current += 2;
        const auto now = std::chrono::steady_clock::now();
        if (!o.quiet && now - last_report >= std::chrono::seconds(2)) {
          progress("  DRR reached D=" + std::to_string(current) + " (target " +
                   std::to_string(dimension) + ")");
          last_report = now;
        }
      }
      // Add positivity for masters and for the additional C integrals,
      // both expressed in the reference coefficients. Reuse state at the
      // next D point instead of rebuilding the entire recurrence product.
      append(state);
      append(multiply(expand_at(c, dimension, o.epord, "C"), state));
    }
    // Sort unknowns into topological blocks, assign inequalities to their
    // latest block, then use scalar bounds or the coupled SoPlex fallback.
    // Earlier intervals are projected conservatively; each stage verifies
    // its bounds before passing them to later stages.
    progress("Solving coefficients in topological order...");
    solve_staged(data, variables, known, edges, o.seconds);
    if (!o.output.empty()) {
      write_mathematica(o.output, known, o.epord, normalization, o.dimref);
      progress("Wrote Mathematica X vector to " + o.output.string());
    }
    progress("Calculation complete; releasing calculation data...");
    return 0;
  } catch (const std::invalid_argument &e) {
    std::cerr << "error: " << e.what() << "\nRun 'ps-pos-drr --help' for usage and examples.\n";
    return 2;
  } catch (const std::exception &e) {
    std::cerr << "error: " << e.what() << '\n';
    return 1;
  }
}
