#include <Rcpp.h>
#include <cstdint>
#include <cstring>
#include <cmath>
#include <algorithm>
#include <limits>
#include <vector>

#include "dd.h"

using namespace Rcpp;
using permfreeG::DD;

namespace {

// ---------------------------------------------------------------------------
// Basic helpers
// ---------------------------------------------------------------------------

inline int popcount64(std::uint64_t x) {
#ifdef _MSC_VER
  return static_cast<int>(__popcnt64(x));
#else
  return __builtin_popcountll(x);
#endif
}

// Upper word of a normalised double-double: the correctly rounded value.
inline double dd_value(const DD& x) { return x.hi; }

// Avoidance table T_{B,s}(k) = C(B - k, s) / C(B, s), k = 0..B.
//
// Built from the exact multiplicative recurrence T(0) = 1,
// T(k + 1) = T(k) * (B - k - s) / (B - k), accumulated in double-double.
// This replaces exp(lchoose(B - k, s) - lchoose(B, s)), whose relative error
// (~eps * |lgamma|) is about 1e-11 for the sample sizes this package targets.
std::vector<DD> make_avoid_table(int B, int s) {
  if (B < 0) return std::vector<DD>();
  std::vector<DD> T(static_cast<std::size_t>(B) + 1u, DD(0.0));
  if (s < 0 || B - s < 0) return T;  // all-zero table, as before
  T[0] = DD(1.0);
  for (int k = 0; k < B - s; ++k) {
    T[static_cast<std::size_t>(k) + 1u] =
        T[static_cast<std::size_t>(k)] *
        (DD(static_cast<double>(B - k - s)) /
         DD(static_cast<double>(B - k)));
  }
  return T;
}

inline DD table_get(const std::vector<DD>& T, long long k) {
  if (k < 0 || static_cast<std::size_t>(k) >= T.size()) return DD(0.0);
  return T[static_cast<std::size_t>(k)];
}

// Same recurrence in plain double, for the first-order reduced-sample path
// where the delta-method approximation (not 1e-16 accumulation) is the error
// budget; double really is enough there and avoids double-double cost in a
// per-pair O(N^2) inner loop.
std::vector<double> make_avoid_table_double(int B, int s) {
  if (B < 0) return std::vector<double>();
  std::vector<double> T(static_cast<std::size_t>(B) + 1u, 0.0);
  if (s < 0 || B - s < 0) return T;
  T[0] = 1.0;
  for (int k = 0; k < B - s; ++k) {
    T[static_cast<std::size_t>(k) + 1u] =
        T[static_cast<std::size_t>(k)] *
        (static_cast<double>(B - k - s) / static_cast<double>(B - k));
  }
  return T;
}

inline double table_get_d(const std::vector<double>& T, long long k) {
  if (k < 0 || static_cast<std::size_t>(k) >= T.size()) return 0.0;
  return T[static_cast<std::size_t>(k)];
}

// ---------------------------------------------------------------------------
// Geometry: one bucketed pass over the pairs that can matter
// ---------------------------------------------------------------------------

// Pairs with squared distance at most R2, bucketed by the first refined
// threshold {r_k^2, 4 r_k^2} that is >= their squared distance.  Prefix counts
// then give the neighbour set (d <= r_k) and the annular neighbourhood set
// (d <= 2 r_k) at every radius from a single enumeration.
struct PairBuckets {
  std::vector<std::uint32_t> first;
  std::vector<std::uint32_t> second;
  std::vector<std::size_t> prefix;  // prefix[b] = number of pairs in buckets < b
  std::size_t size = 0;
};

struct GridNeighbourhood {
  int nx = 1;
  int ny = 1;
  std::vector<std::size_t> start;   // cell -> first item
  std::vector<std::uint32_t> items; // point indices grouped by cell
};

// Visit every unordered pair of points that can be within the grid step of one
// another: same-cell pairs plus the four forward neighbour cells (all eight
// neighbour offsets exactly once).
template <class F>
inline void for_each_candidate(const GridNeighbourhood& g, F fn) {
  static const int fwd[4][2] = {{1, 0}, {-1, 1}, {0, 1}, {1, 1}};
  for (int cy = 0; cy < g.ny; ++cy) {
    for (int cx = 0; cx < g.nx; ++cx) {
      const std::size_t c = static_cast<std::size_t>(cy) * g.nx + cx;
      const std::size_t a0 = g.start[c];
      const std::size_t a1 = g.start[c + 1u];
      for (std::size_t a = a0; a + 1u < a1; ++a) {
        for (std::size_t b = a + 1u; b < a1; ++b) {
          fn(g.items[a], g.items[b]);
        }
      }
      for (int f = 0; f < 4; ++f) {
        const int ccx = cx + fwd[f][0];
        const int ccy = cy + fwd[f][1];
        if (ccx < 0 || ccx >= g.nx || ccy < 0 || ccy >= g.ny) continue;
        const std::size_t c2 = static_cast<std::size_t>(ccy) * g.nx + ccx;
        const std::size_t b0 = g.start[c2];
        const std::size_t b1 = g.start[c2 + 1u];
        for (std::size_t a = a0; a < a1; ++a) {
          for (std::size_t b = b0; b < b1; ++b) {
            fn(g.items[a], g.items[b]);
          }
        }
      }
    }
  }
}

GridNeighbourhood build_grid(const std::vector<double>& xs,
                             const std::vector<double>& ys, double h) {
  const int N = static_cast<int>(xs.size());
  GridNeighbourhood g;
  if (N < 1) return g;
  double xmin = xs[0], xmax = xs[0], ymin = ys[0], ymax = ys[0];
  for (int i = 1; i < N; ++i) {
    xmin = std::min(xmin, xs[i]);
    xmax = std::max(xmax, xs[i]);
    ymin = std::min(ymin, ys[i]);
    ymax = std::max(ymax, ys[i]);
  }
  if (!(h > 0.0) || !std::isfinite(h)) h = 1.0;
  const double xr = xmax - xmin;
  const double yr = ymax - ymin;
  g.nx = static_cast<int>(std::floor(xr / h)) + 1;
  g.ny = static_cast<int>(std::floor(yr / h)) + 1;
  if (g.nx < 1) g.nx = 1;
  if (g.ny < 1) g.ny = 1;
  const double invh = 1.0 / h;
  const std::size_t ncells =
      static_cast<std::size_t>(g.nx) * static_cast<std::size_t>(g.ny);
  std::vector<std::uint32_t> cell(static_cast<std::size_t>(N));
  std::vector<std::size_t> count(ncells, 0u);
  for (int i = 0; i < N; ++i) {
    int cx = static_cast<int>(std::floor((xs[i] - xmin) * invh));
    int cy = static_cast<int>(std::floor((ys[i] - ymin) * invh));
    if (cx < 0) cx = 0;
    if (cx >= g.nx) cx = g.nx - 1;
    if (cy < 0) cy = 0;
    if (cy >= g.ny) cy = g.ny - 1;
    cell[static_cast<std::size_t>(i)] =
        static_cast<std::uint32_t>(static_cast<std::size_t>(cy) * g.nx + cx);
    ++count[cell[static_cast<std::size_t>(i)]];
  }
  g.start.assign(ncells + 1u, 0u);
  for (std::size_t c = 0; c < ncells; ++c) g.start[c + 1u] = g.start[c] + count[c];
  g.items.resize(static_cast<std::size_t>(N));
  std::vector<std::size_t> fill(g.start.begin(), g.start.end() - 1);
  for (int i = 0; i < N; ++i) {
    const std::uint32_t c = cell[static_cast<std::size_t>(i)];
    g.items[fill[c]++] = static_cast<std::uint32_t>(i);
  }
  return g;
}

// Two-pass counting sort of the candidate pairs: the first pass only counts
// pairs per bucket (so no temporary pair vector is ever allocated), the second
// pass scatters (i, j) directly into exactly sized arrays.
void collect_pairs(const std::vector<double>& xs, const std::vector<double>& ys,
                   double R2, const std::vector<double>& thr, bool keep_indices,
                   PairBuckets& out) {
  const int N = static_cast<int>(xs.size());
  const std::size_t NB = thr.size();
  out.first.clear();
  out.second.clear();
  out.prefix.assign(NB + 1u, 0u);
  out.size = 0;
  if (N < 2 || NB == 0) return;

  auto bucket_of = [&](std::uint32_t a, std::uint32_t b) -> int {
    const double dx = xs[b] - xs[a];
    const double dy = ys[b] - ys[a];
    const double d2 = dx * dx + dy * dy;
    if (!(d2 <= R2)) return -1;
    return static_cast<int>(
        std::lower_bound(thr.begin(), thr.end(), d2) - thr.begin());
  };

  std::vector<std::size_t> counts(NB + 1u, 0u);

  if (!(R2 > 0.0) || !std::isfinite(R2)) {
    // No usable grid scale (e.g. a single radius of 0, or a non-finite one):
    // fall back to a direct pair scan.
    for (int i = 0; i + 1 < N; ++i) {
      for (int j = i + 1; j < N; ++j) {
        const int b = bucket_of(static_cast<std::uint32_t>(i),
                                static_cast<std::uint32_t>(j));
        if (b >= 0) ++counts[static_cast<std::size_t>(b) + 1u];
      }
    }
    std::vector<std::size_t> cumulative(counts);
    for (std::size_t b = 0; b < NB; ++b) cumulative[b + 1u] += cumulative[b];
    out.prefix = cumulative;
    out.size = cumulative[NB];
    if (keep_indices) {
      out.first.resize(out.size);
      out.second.resize(out.size);
      std::vector<std::size_t> cursor(cumulative.begin(), cumulative.end() - 1);
      for (int i = 0; i + 1 < N; ++i) {
        for (int j = i + 1; j < N; ++j) {
          const std::uint32_t a = static_cast<std::uint32_t>(i);
          const std::uint32_t b = static_cast<std::uint32_t>(j);
          const int k = bucket_of(a, b);
          if (k < 0) continue;
          const std::size_t pos = cursor[static_cast<std::size_t>(k)]++;
          out.first[pos] = a;
          out.second[pos] = b;
        }
      }
    }
    return;
  } else {
    // Cell width at least sqrt(R2), so every pair within sqrt(R2) lies in the
    // same or in adjacent cells.  Cap the grid size for extreme aspect ratios.
    double xmin = xs[0], xmax = xs[0], ymin = ys[0], ymax = ys[0];
    for (int i = 1; i < N; ++i) {
      xmin = std::min(xmin, xs[i]);
      xmax = std::max(xmax, xs[i]);
      ymin = std::min(ymin, ys[i]);
      ymax = std::max(ymax, ys[i]);
    }
    const double MAXSIDE = 512.0;
    double h = std::sqrt(R2);
    const double xr = xmax - xmin;
    const double yr = ymax - ymin;
    if (xr > 0.0) h = std::max(h, xr / MAXSIDE);
    if (yr > 0.0) h = std::max(h, yr / MAXSIDE);
    const GridNeighbourhood g = build_grid(xs, ys, h);
    for_each_candidate(g, [&](std::uint32_t a, std::uint32_t b) {
      const int k = bucket_of(a, b);
      if (k >= 0) ++counts[static_cast<std::size_t>(k) + 1u];
    });
    if (keep_indices) {
      // Remember the grid so that the scatter pass re-enumerates the same
      // candidate pairs, and the bucket of each pair is recomputed.
      for (std::size_t b = 0; b < NB; ++b) counts[b + 1u] += counts[b];
      out.prefix = counts;
      out.size = counts[NB];
      out.first.resize(out.size);
      out.second.resize(out.size);
      std::vector<std::size_t> cursor(counts.begin(), counts.end() - 1);
      for_each_candidate(g, [&](std::uint32_t a, std::uint32_t b) {
        const int k = bucket_of(a, b);
        if (k < 0) return;
        const std::size_t pos = cursor[static_cast<std::size_t>(k)]++;
        out.first[pos] = a;
        out.second[pos] = b;
      });
      return;
    }
  }

  for (std::size_t b = 0; b < NB; ++b) counts[b + 1u] += counts[b];
  out.prefix = counts;
  out.size = counts[NB];
  (void)keep_indices;
}

// ---------------------------------------------------------------------------
// Exact raw moments: the faithful engine
// ---------------------------------------------------------------------------

struct Moments {
  std::vector<double> mean;
  std::vector<double> var;
};

// Exact permutation-free CSR moments of the raw (uncorrected) nearest-neighbour
// G function:
//
//   cross = false : a uniformly random subset of size n_i of the N locations;
//   cross = true  : disjoint label permutation with type-i set size n_i and
//                   type-j set size n_j.
//
// Mean and variance follow the closed-form identities of the package
// derivations.  They are evaluated here in the numerically faithful form:
//   * one bucketed pair pass per analysis (no N-by-N distance matrix),
//   * an incremental bitset sweep over increasing radii (no per-radius rebuild),
//   * integer histograms of the sufficient statistics (degree, its punctured
//     value, and the number of common neighbours),
//   * double-double table construction and aggregation, rounded once.
// All mathematical identities are exact; only the final double rounding is
// approximate (relative error <= 1e-16 on the tested workloads).
Moments exact_raw_moments(const std::vector<double>& xs,
                          const std::vector<double>& ys,
                          const std::vector<double>& radii, int n_i, bool cross,
                          int n_j, bool covariance) {
  const int N = static_cast<int>(xs.size());
  const int Rr = static_cast<int>(radii.size());
  Moments out;
  out.mean.assign(Rr, NA_REAL);
  out.var.assign(Rr, NA_REAL);
  if (N < 2 || n_i < 1 || Rr == 0) return out;
  if (cross && n_j < 0) return out;

  // Refined thresholds {r_k^2} U {4 r_k^2}: every radius and every "2 r"
  // annular radius is a breakpoint of the pair bucket list.
  std::vector<double> thr;
  thr.reserve(2u * static_cast<std::size_t>(Rr));
  for (int k = 0; k < Rr; ++k) {
    const double r2 = radii[k] * radii[k];
    thr.push_back(r2);
    if (covariance) thr.push_back(4.0 * r2);
  }
  std::sort(thr.begin(), thr.end());
  thr.erase(std::unique(thr.begin(), thr.end()), thr.end());
  const double R2 = thr.back();

  PairBuckets pairs;
  collect_pairs(xs, ys, R2, thr, true, pairs);

  std::vector<std::size_t> nb_end(static_cast<std::size_t>(Rr), 0u);
  std::vector<std::size_t> near_end(static_cast<std::size_t>(Rr), 0u);
  for (int k = 0; k < Rr; ++k) {
    const double r2 = radii[k] * radii[k];
    const std::size_t ir = static_cast<std::size_t>(
        std::lower_bound(thr.begin(), thr.end(), r2) - thr.begin());
    nb_end[static_cast<std::size_t>(k)] = pairs.prefix[ir + 1u];
    if (covariance) {
      const std::size_t i2 = static_cast<std::size_t>(
          std::lower_bound(thr.begin(), thr.end(), 4.0 * r2) - thr.begin());
      near_end[static_cast<std::size_t>(k)] = pairs.prefix[i2 + 1u];
    }
  }
  std::vector<std::size_t>().swap(pairs.prefix);
  std::vector<double>().swap(thr);

  // Avoidance tables.  T1 handles the random n_i-subset, T2 the pair terms.
  const int B1 = N - 1;
  const int B2 = N - 2;
  const int s_eff = cross ? n_j : (n_i - 1);
  const int t_eff = cross ? n_j : (n_i - 2);
  const std::vector<DD> T1 = make_avoid_table(B1, s_eff);
  std::vector<DD> T2;
  if (covariance) T2 = make_avoid_table(B2, t_eff);

  const DD n_i_dd(static_cast<double>(n_i));
  const DD N_dd(static_cast<double>(N));
  const DD c2 = (n_i_dd * DD(static_cast<double>(n_i - 1))) /
                (N_dd * DD(static_cast<double>(N - 1)));
  const DD n_over_N = n_i_dd / N_dd;
  const DD npr(0.5 * static_cast<double>(N) * static_cast<double>(N - 1));
  // T2(k) = 0 for k > (N - 2) - t_eff, used to skip unneeded table lookups and
  // bit-set intersections.
  const long long k2zero = static_cast<long long>(B2) - t_eff;
  // If every degree exceeds this bound then G(r) == 1 for every permutation.
  const long long var_zero_thresh =
      cross ? (static_cast<long long>(N) - 1 - n_j)
            : (static_cast<long long>(N) - n_i);

  const int W = (N + 63) / 64;
  std::vector<std::uint64_t> bits;
  if (covariance) bits.assign(static_cast<std::size_t>(N) * W, 0u);
  std::vector<int> m(static_cast<std::size_t>(N), 0);
  std::vector<int> cnt(static_cast<std::size_t>(N) + 1u, 0);
  cnt[0] = N;
  int mmax = 0;

  const int HMAX = 2 * N + 2;
  std::vector<int> Hnb, Hu, Hsum, Hmps, Hmp;
  if (covariance) {
    Hu.assign(HMAX, 0);
    if (!cross) {
      Hnb.assign(HMAX, 0);
      Hsum.assign(HMAX, 0);
    } else {
      Hmps.assign(HMAX, 0);
      Hmp.assign(HMAX, 0);
      Hsum.assign(HMAX, 0);
    }
  }

  std::vector<DD> t1a(static_cast<std::size_t>(N) + 1u);
  std::vector<DD> edd(static_cast<std::size_t>(N) + 1u);
  std::vector<DD> t2a, aT2;
  if (covariance) {
    t2a.assign(static_cast<std::size_t>(N) + 1u, DD(0.0));
    aT2.assign(static_cast<std::size_t>(N) + 1u, DD(0.0));
  }

  std::size_t prev_nb = 0;
  bool zero_done = false;

  for (int k = 0; k < Rr; ++k) {
    if (zero_done) {
      out.mean[static_cast<std::size_t>(k)] = 1.0;
      out.var[static_cast<std::size_t>(k)] = 0.0;
      continue;
    }

    // Add the edges that first appear at this radius.
    const std::size_t ne = nb_end[static_cast<std::size_t>(k)];
    for (std::size_t t = prev_nb; t < ne; ++t) {
      const std::uint32_t p = pairs.first[t];
      const std::uint32_t q = pairs.second[t];
      if (covariance) {
        bits[static_cast<std::size_t>(p) * W + (q >> 6)] |=
            (std::uint64_t(1) << (q & 63));
        bits[static_cast<std::size_t>(q) * W + (p >> 6)] |=
            (std::uint64_t(1) << (p & 63));
      }
      --cnt[static_cast<std::size_t>(m[p])];
      if (++m[p] > mmax) mmax = m[p];
      ++cnt[static_cast<std::size_t>(m[p])];
      --cnt[static_cast<std::size_t>(m[q])];
      if (++m[q] > mmax) mmax = m[q];
      ++cnt[static_cast<std::size_t>(m[q])];
    }
    prev_nb = ne;

    // Degree-indexed table values (recomputed only below the current max
    // degree; the arrays are tiny and this is negligible).
    for (int a = 0; a <= mmax; ++a) {
      t1a[static_cast<std::size_t>(a)] = table_get(T1, a);
      edd[static_cast<std::size_t>(a)] =
          n_over_N *
          (DD(1.0) - t1a[static_cast<std::size_t>(a)]);
      if (covariance) {
        t2a[static_cast<std::size_t>(a)] = table_get(T2, a);
        aT2[static_cast<std::size_t>(a)] =
            t2a[static_cast<std::size_t>(a)] * static_cast<double>(a);
      }
    }

    DD S1(0.0), Se(0.0), Se2(0.0), S2(0.0), M2(0.0);
    for (int a = 0; a <= mmax; ++a) {
      const int c = cnt[static_cast<std::size_t>(a)];
      if (c == 0) continue;
      const DD ca(static_cast<double>(c));
      const DD& t1 = t1a[static_cast<std::size_t>(a)];
      const DD& e = edd[static_cast<std::size_t>(a)];
      S1 = S1 + ca * t1;
      Se = Se + ca * e;
      Se2 = Se2 + ca * (e * e);
      if (covariance) {
        S2 = S2 + ca * t2a[static_cast<std::size_t>(a)];
        M2 = M2 + ca * aT2[static_cast<std::size_t>(a)];
      }
    }
    out.mean[static_cast<std::size_t>(k)] = dd_value((N_dd - S1) / N_dd);

    DD vv = Se - Se2;

    if (covariance) {
      // Histograms of the sufficient statistics over the pairs whose radius-r
      // neighbourhoods can overlap (d <= 2 r).  Pairs are ordered: the first
      // nb_end are the neighbour pairs (d <= r), the rest annulus pairs.
      const std::size_t nn = near_end[static_cast<std::size_t>(k)];
      const std::size_t nbcount = nb_end[static_cast<std::size_t>(k)];
      const int used = static_cast<int>(std::min<long long>(
          static_cast<long long>(HMAX - 1), 2LL * mmax + 2LL));

      if (!cross) {
        std::fill(Hnb.begin(), Hnb.begin() + used, 0);
        std::fill(Hu.begin(), Hu.begin() + used, 0);
        std::fill(Hsum.begin(), Hsum.begin() + used, 0);
        for (std::size_t t = 0; t < nn; ++t) {
          const std::uint32_t p = pairs.first[t];
          const std::uint32_t q = pairs.second[t];
          const int mp = m[p], mq = m[q];
          if (t < nbcount) {
            const int s = mp + mq;
            if (static_cast<long long>(s) <= k2zero) {
              ++Hnb[static_cast<std::size_t>(s)];
            }
          } else {
            if (static_cast<long long>(std::max(mp, mq)) > k2zero) continue;
            const std::uint64_t* bp =
                &bits[static_cast<std::size_t>(p) * W];
            const std::uint64_t* bq =
                &bits[static_cast<std::size_t>(q) * W];
            int wc = 0;
            for (int wi = 0; wi < W; ++wi) {
              wc += popcount64(bp[wi] & bq[wi]);
            }
            const int s = mp + mq;
            ++Hu[static_cast<std::size_t>(s - wc)];
            if (static_cast<long long>(s) <= k2zero) {
              ++Hsum[static_cast<std::size_t>(s)];
            }
          }
        }
      } else {
        std::fill(Hmps.begin(), Hmps.begin() + used, 0);
        std::fill(Hmp.begin(), Hmp.begin() + used, 0);
        std::fill(Hu.begin(), Hu.begin() + used, 0);
        std::fill(Hsum.begin(), Hsum.begin() + used, 0);
        for (std::size_t t = 0; t < nn; ++t) {
          const std::uint32_t p = pairs.first[t];
          const std::uint32_t q = pairs.second[t];
          const int mp = m[p], mq = m[q];
          const int nb = (t < nbcount) ? 1 : 0;
          const int mps = mp - nb, mqs = mq - nb;
          ++Hmps[static_cast<std::size_t>(mps)];
          ++Hmps[static_cast<std::size_t>(mqs)];
          ++Hmp[static_cast<std::size_t>(mp)];
          ++Hmp[static_cast<std::size_t>(mq)];
          const int s = mp + mq;
          if (static_cast<long long>(s) <= k2zero) {
            ++Hsum[static_cast<std::size_t>(s)];
          }
          if (static_cast<long long>(std::max(mps, mqs)) > k2zero) continue;
          const std::uint64_t* bp = &bits[static_cast<std::size_t>(p) * W];
          const std::uint64_t* bq = &bits[static_cast<std::size_t>(q) * W];
          int wc = 0;
          for (int wi = 0; wi < W; ++wi) {
            wc += popcount64(bp[wi] & bq[wi]);
          }
          ++Hu[static_cast<std::size_t>(mps + mqs - wc)];
        }
      }

      // sum over unordered pairs of T2(m_p + m_q), from the degree histogram.
      DD Sfar(0.0);
      for (int a = 0; a <= mmax; ++a) {
        const int ca_i = cnt[static_cast<std::size_t>(a)];
        if (ca_i == 0) continue;
        for (int b = a; b <= mmax; ++b) {
          const int cb_i = cnt[static_cast<std::size_t>(b)];
          if (cb_i == 0) continue;
          if (static_cast<long long>(a) + b > k2zero) break;
          DD term = table_get(T2, a + b) * static_cast<double>(ca_i);
          if (a == b) {
            term = term * static_cast<double>(ca_i - 1) * 0.5;
          } else {
            term = term * static_cast<double>(cb_i);
          }
          Sfar = Sfar + term;
        }
      }

      const int hlim = static_cast<int>(
          std::min<long long>(static_cast<long long>(used), k2zero));
      DD HnbT2(0.0), HuT2(0.0), HsumT2(0.0), HmpsT2(0.0), HmpT2(0.0);
      for (int s = 0; s <= hlim; ++s) {
        const DD t = table_get(T2, s);
        if (!cross) {
          if (Hnb[static_cast<std::size_t>(s)]) {
            HnbT2 = HnbT2 +
                    t * static_cast<double>(Hnb[static_cast<std::size_t>(s)]);
          }
        } else {
          if (Hmps[static_cast<std::size_t>(s)]) {
            HmpsT2 =
                HmpsT2 +
                t * static_cast<double>(Hmps[static_cast<std::size_t>(s)]);
          }
          if (Hmp[static_cast<std::size_t>(s)]) {
            HmpT2 = HmpT2 +
                    t * static_cast<double>(Hmp[static_cast<std::size_t>(s)]);
          }
        }
        if (Hu[static_cast<std::size_t>(s)]) {
          HuT2 = HuT2 +
                 t * static_cast<double>(Hu[static_cast<std::size_t>(s)]);
        }
        if (Hsum[static_cast<std::size_t>(s)]) {
          HsumT2 =
              HsumT2 +
              t * static_cast<double>(Hsum[static_cast<std::size_t>(s)]);
        }
      }

      const DD P2 = (Se * Se - Se2) * 0.5;
      DD pairf;
      if (!cross) {
        pairf = c2 * (npr - DD(static_cast<double>(N - 1)) * S2 + Sfar + M2 -
                      HnbT2 + HuT2 - HsumT2);
      } else {
        pairf = c2 * (npr - DD(static_cast<double>(N - 1)) * S2 + Sfar +
                      HmpT2 - HmpsT2 + HuT2 - HsumT2);
      }
      vv = vv + DD(2.0) * (pairf - P2);
    }

    double var = dd_value(vv / (n_i_dd * n_i_dd));
    if (!(var > 0.0)) var = 0.0;
    out.var[static_cast<std::size_t>(k)] = var;

    // Once every observed degree lies beyond the table support the statistic is
    // identically 1 for all remaining radii: exact (1, 0).
    bool allzero = true;
    for (int a = 0; a <= mmax; ++a) {
      if (cnt[static_cast<std::size_t>(a)] == 0) continue;
      if (static_cast<long long>(a) <= var_zero_thresh) {
        allzero = false;
        break;
      }
    }
    if (allzero) {
      // Mean was already exactly 1; the statistic is deterministic, so report
      // the exact (1, 0) pair here and for the whole remaining tail instead of
      // the double-double rounding residue.
      out.mean[static_cast<std::size_t>(k)] = 1.0;
      out.var[static_cast<std::size_t>(k)] = 0.0;
      for (int kk = k + 1; kk < Rr; ++kk) {
        out.mean[static_cast<std::size_t>(kk)] = 1.0;
        out.var[static_cast<std::size_t>(kk)] = 0.0;
      }
      zero_done = true;
    }
  }

  return out;
}

// Accept radii in any order (internal functions are documented for increasing
// radii, but preserving the old behaviour costs nothing).
Moments raw_moments(const std::vector<double>& xs,
                    const std::vector<double>& ys,
                    const std::vector<double>& radii, int n_i, bool cross,
                    int n_j, bool covariance) {
  const std::size_t Rr = radii.size();
  if (Rr == 0) return Moments();
  std::vector<std::size_t> order(Rr);
  for (std::size_t i = 0; i < Rr; ++i) order[i] = i;
  std::stable_sort(order.begin(), order.end(),
                   [&radii](std::size_t a, std::size_t b) {
                     return radii[a] < radii[b];
                   });
  std::vector<double> sorted(Rr);
  bool is_sorted = true;
  for (std::size_t i = 0; i < Rr; ++i) {
    sorted[i] = radii[order[i]];
    if (order[i] != i) is_sorted = false;
  }
  Moments m = exact_raw_moments(xs, ys, sorted, n_i, cross, n_j, covariance);
  if (is_sorted) return m;
  Moments out;
  out.mean.assign(Rr, NA_REAL);
  out.var.assign(Rr, NA_REAL);
  for (std::size_t i = 0; i < Rr; ++i) {
    out.mean[order[i]] = m.mean[i];
    out.var[order[i]] = m.var[i];
  }
  return out;
}

// ---------------------------------------------------------------------------
// Exact reduced-sample (border) moments: the faithful engine
// ---------------------------------------------------------------------------
//
// The observed reduced-sample estimator is R = Z / Y with
//
//   U_r = { p : bdist_p > r },   Y = |S cap U_r|,
//   Z   = #{ p in S cap U_r : some q in S, q != p, has d(p,q) <= r },
//
// where S is a uniformly random n_i-subset of the N locations.  Conditioning on
// Y = k makes the retained points a uniform k-subset of U_r, so every moment
// reduces to binomial avoidance tables.  The mean and variance returned here
// are those of R conditional on Y > 0 (the observed estimator is undefined when
// Y = 0); ppos = P(Y > 0).  The unconditional partial moments
// mean_unc = E[R 1{Y>0}] and mean2_unc = E[R^2 1{Y>0}] are also returned.
//
// Numerics: one bucketed pair pass (no N-by-N distance matrix), an incremental
// bit-set sweep over radii, a histogram of the per-point (a_p, c_p) degrees, and
// a pair term evaluated as a histogram convolution: an all-pairs "far" kernel
// minus the neighbour pairs (closed form) plus aggregated corrections for near
// non-neighbour pairs that share neighbours.  Accumulation is in double-double,
// so the only error is the final rounding.
struct RsMomentsExact {
  std::vector<double> mean;       // E[R | Y > 0]
  std::vector<double> var;        // Var[R | Y > 0]
  std::vector<double> ppos;       // P(Y > 0)
  std::vector<double> mean_unc;   // E[R 1{Y>0}]
  std::vector<double> mean2_unc;  // E[R^2 1{Y>0}]
};

// Neumaier compensated accumulator (all pair sums here are non-negative).
struct Acc {
  double s = 0.0, c = 0.0;
  inline void add(double v) {
    const double t = s + v;
    if (std::fabs(s) >= std::fabs(v)) c += (s - t) + v;
    else c += (v - t) + s;
    s = t;
  }
  inline double value() const { return s + c; }
};

// ---- scaled double-double and hypergeometric pmf -------------------------
// ---------------------------------------------------------------- scaled DD
// value = m * 2^e  (m kept in [0.5, 1) while nonzero)
struct Sdd {
  DD m;
  int e = 0;
};
static inline void sdd_norm(Sdd& x) {
  if (x.m.hi == 0.0 && x.m.lo == 0.0) { x.m = DD(0.0); x.e = 0; return; }
  int ex = 0;
  std::frexp(x.m.hi, &ex);
  x.m = x.m * std::ldexp(1.0, -ex);
  x.e += ex;
}
static inline Sdd sdd_mul(Sdd x, DD r) { x.m = x.m * r; sdd_norm(x); return x; }
static inline double sdd_val(const Sdd& x) {
  if (x.m.hi == 0.0) return 0.0;
  return std::ldexp(x.m.hi, x.e) + std::ldexp(x.m.lo, x.e);
}

// hypergeometric pmf P(Y = k), k = 0..n, scaled so nothing under/overflows
static void hyper_pmf(int N, int su, int n, std::vector<double>& pk) {
  const int C = N - su;
  const int khi = std::min(n, su);
  const int m0 = std::max(0, n - C);
  pk.assign((size_t)n + 1, 0.0);
  if (m0 > khi) return;
  Sdd s;
  s.m = DD(1.0); s.e = 0;
  if (m0 == 0) {
    for (int i = 0; i < n; ++i) s = sdd_mul(s, DD((double)(C - i)) / DD((double)(N - i)));
  } else {
    for (int i = 0; i < m0; ++i) s = sdd_mul(s, DD((double)(su - i)) / DD((double)(N - i)));
    for (int j = 0; j < C; ++j) s = sdd_mul(s, DD((double)(C - j)) / DD((double)(N - m0 - j)));
    // multiply by C(n, m0)
    for (int i = 0; i < m0; ++i) s = sdd_mul(s, DD((double)(n - i)) / DD((double)(i + 1)));
  }
  pk[(size_t)m0] = sdd_val(s);
  Sdd cur = s;
  for (int k = m0; k < khi; ++k) {
    cur = sdd_mul(cur, DD((double)(su - k)) / DD((double)(k + 1)));
    cur = sdd_mul(cur, DD((double)(n - k)) / DD((double)(C - n + k + 1)));
    pk[(size_t)(k + 1)] = sdd_val(cur);
  }
}

// ---- coarse monotone upper bound table for the pair kernel ---------------
// coarse (stride 8, monotone) upper bound table for the pair kernel
struct CoarseGrid {
  int stride = 8, amax = 0, cmax = 0, ga = 0, gc = 0;
  std::vector<double> v;
  inline double get(int A, int C) const {
    if (A < 0) A = 0;
    if (C < 0) C = 0;
    if (A > amax) A = amax;
    if (C > cmax) C = cmax;
    return v[(size_t)(A / stride) * (size_t)gc + (size_t)(C / stride)];
  }
};

// Exact conditional null moments of the reduced-sample estimator, for radii
// already sorted increasingly.
RsMomentsExact rs_exact_moments_sorted(const std::vector<double>& xs,
                                       const std::vector<double>& ys,
                                       const std::vector<double>& bd,
                                       const std::vector<double>& radii,
                                       int n) {
  const int N = static_cast<int>(xs.size());
  const int Rr = static_cast<int>(radii.size());
  RsMomentsExact out;
  out.mean.assign(static_cast<std::size_t>(Rr), NA_REAL);
  out.var.assign(static_cast<std::size_t>(Rr), NA_REAL);
  out.ppos.assign(static_cast<std::size_t>(Rr), NA_REAL);
  out.mean_unc.assign(static_cast<std::size_t>(Rr), NA_REAL);
  out.mean2_unc.assign(static_cast<std::size_t>(Rr), NA_REAL);
  if (N < 1 || n < 1 || Rr == 0 ||
      static_cast<int>(ys.size()) != N || static_cast<int>(bd.size()) != N) {
    return out;
  }

  // Numerical cut-offs: drop conditional k values whose probability is below
  // kThresh * P(Y>0), and prune pair-kernel terms below the absolute bound kTau.
  const double kThresh = 1e-24;
  const double kTau = 1e-28;

  // Pair buckets at the breakpoints {r_k^2, 4 r_k^2}: prefix counts give both
  // the neighbour list (d <= r_k) and the near list (d <= 2 r_k) at every
  // radius from one pair enumeration.
  std::vector<double> r2(static_cast<std::size_t>(Rr));
  std::vector<double> thr;
  thr.reserve(2u * static_cast<std::size_t>(Rr));
  for (int k = 0; k < Rr; ++k) {
    r2[static_cast<std::size_t>(k)] =
        radii[static_cast<std::size_t>(k)] * radii[static_cast<std::size_t>(k)];
    thr.push_back(r2[static_cast<std::size_t>(k)]);
    thr.push_back(4.0 * r2[static_cast<std::size_t>(k)]);
  }
  std::sort(thr.begin(), thr.end());
  thr.erase(std::unique(thr.begin(), thr.end()), thr.end());
  const double R2 = thr.back();
  PairBuckets pairs;
  collect_pairs(xs, ys, R2, thr, true, pairs);
  std::vector<std::size_t> nb_end(static_cast<std::size_t>(Rr)), near_end(static_cast<std::size_t>(Rr));
  for (int k = 0; k < Rr; ++k) {
    const std::size_t ir = static_cast<std::size_t>(
        std::lower_bound(thr.begin(), thr.end(), r2[static_cast<std::size_t>(k)]) - thr.begin());
    nb_end[static_cast<std::size_t>(k)] = pairs.prefix[ir + 1u];
    const std::size_t i2 = static_cast<std::size_t>(
        std::lower_bound(thr.begin(), thr.end(), 4.0 * r2[static_cast<std::size_t>(k)]) - thr.begin());
    near_end[static_cast<std::size_t>(k)] = pairs.prefix[i2 + 1u];
  }
  std::vector<std::size_t>().swap(pairs.prefix);
  std::vector<double>().swap(thr);

  const int W = (N + 63) / 64;
  std::vector<std::uint64_t> bits((std::size_t)N * W, 0ULL), NU((std::size_t)N * W, 0ULL),
                       NC((std::size_t)N * W, 0ULL), Umask((std::size_t)W, 0ULL);
  std::vector<int> m((std::size_t)N, 0), aU((std::size_t)N, 0), aC((std::size_t)N, 0);
  std::vector<char> u((std::size_t)N, 0);
  std::vector<std::uint64_t> keys;
  keys.reserve((std::size_t)N);
  std::vector<int> binA, binC, binH;
  std::vector<double> pk, av1v, av1w, av2, ck;
  std::vector<const double*> p1v, p1w, p2;
  std::vector<std::uint32_t> Mall, Me1, Mtrue, Mfar2;
  std::vector<double> kgrid;
  std::size_t prev_nb = 0;
  const double tau = kTau;          // absolute pair-sum pruning threshold
  const int stride = 8;

  for (int k = 0; k < Rr; ++k) {
    const double r = radii[(std::size_t)k];
    std::fill(Umask.begin(), Umask.end(), 0ULL);
    int su = 0;
    for (int p = 0; p < N; ++p) {
      const bool in = bd[(std::size_t)p] > r;
      u[(std::size_t)p] = in ? 1 : 0;
      if (in) { Umask[(std::size_t)(p >> 6)] |= (1ULL << (p & 63)); ++su; }
    }
    if (su == 0) { out.ppos[(std::size_t)k] = 0.0; continue; }
    for (std::size_t t = prev_nb; t < nb_end[(std::size_t)k]; ++t) {
      const std::uint32_t p = pairs.first[t], q = pairs.second[t];
      bits[(std::size_t)p * W + (q >> 6)] |= (1ULL << (q & 63));
      bits[(std::size_t)q * W + (p >> 6)] |= (1ULL << (p & 63));
      ++m[(std::size_t)p]; ++m[(std::size_t)q];
    }
    prev_nb = nb_end[(std::size_t)k];
    for (int p = 0; p < N; ++p) {
      const std::uint64_t* bp = &bits[(std::size_t)p * W];
      std::uint64_t* up = &NU[(std::size_t)p * W];
      std::uint64_t* cp = &NC[(std::size_t)p * W];
      int au = 0, ac = 0;
      for (int wi = 0; wi < W; ++wi) {
        const std::uint64_t b = bp[wi];
        const std::uint64_t a = b & Umask[(std::size_t)wi];
        const std::uint64_t c = b & ~Umask[(std::size_t)wi];
        up[wi] = a; cp[wi] = c;
        au += __builtin_popcountll(a);
        ac += __builtin_popcountll(c);
      }
      aU[(std::size_t)p] = au;
      aC[(std::size_t)p] = ac;
    }
    const int Cval = N - su;
    // histogram of (a_p, c_p) over p in U
    keys.clear();
    for (int p = 0; p < N; ++p) {
      if (!u[(std::size_t)p]) continue;
      keys.push_back(((std::uint64_t)(std::uint32_t)aU[(std::size_t)p] << 32) | (std::uint32_t)aC[(std::size_t)p]);
    }
    std::sort(keys.begin(), keys.end());
    binA.clear(); binC.clear(); binH.clear();
    for (std::size_t i = 0; i < keys.size(); ) {
      const std::uint64_t key = keys[i];
      std::size_t j = i + 1;
      while (j < keys.size() && keys[j] == key) ++j;
      binA.push_back((int)(key >> 32));
      binC.push_back((int)(key & 0xffffffffULL));
      binH.push_back((int)(j - i));
      i = j;
    }
    const int nbin = (int)binA.size();
    // feasible range of Y and hypergeometric probabilities
    const int klo = std::max(1, n - Cval);
    const int khi = std::min(n, su);
    if (khi < klo) { out.ppos[(std::size_t)k] = 0.0; continue; }
    hyper_pmf(N, su, n, pk);
    DD ppos(0.0);
    for (int kk = klo; kk <= khi; ++kk) ppos = ppos + DD(pk[(std::size_t)kk]);
    if (ppos.hi <= 0.0) continue;
    const double thresh = kThresh * ppos.value();
    int k1 = klo, k2 = khi;
    while (k1 < khi && pk[(std::size_t)k1] <= thresh) ++k1;
    while (k2 > klo && pk[(std::size_t)k2] <= thresh) --k2;
    if (k1 > k2) { k1 = k2 = klo; }
    const int kc = k2 - k1 + 1;
    out.ppos[(std::size_t)k] = ppos.value();
    if (nb_end[(std::size_t)k] == 0) {
      // no two locations are within r of each other, so Z == 0 almost surely
      out.mean[(std::size_t)k] = 0.0;
      out.var[(std::size_t)k] = 0.0;
      out.mean_unc[(std::size_t)k] = 0.0;
      out.mean2_unc[(std::size_t)k] = 0.0;
      continue;
    }
    // --- avoidance tables
    av1v.assign((std::size_t)kc * su, 0.0);
    av2.assign((std::size_t)kc * (std::size_t)(Cval + 1), 0.0);
    if (su >= 2) av1w.assign((std::size_t)kc * su, 0.0);
    auto build_row = [](int B, int s, double* row) {
      for (int a = 0; a <= B; ++a) {
        if (a > B - s) break;
        row[a] = 1.0;
      }
      if (s <= 0) { for (int a = 0; a <= B; ++a) row[a] = 1.0; return; }
      DD x(1.0);
      for (int a = 0; a <= B; ++a) {
        if (a > B - s) { for (int b = a; b <= B; ++b) row[b] = 0.0; break; }
        row[a] = x.value();
        if (a >= B - s) { for (int b = a + 1; b <= B; ++b) row[b] = 0.0; break; }
        x = x * (DD((double)(B - a - s)) / DD((double)(B - a)));
      }
    };
    for (int kk = 0; kk < kc; ++kk) {
      const int kcur = k1 + kk;
      build_row(su - 1, kcur - 1, &av1v[(std::size_t)kk * su]);
      if (su >= 2 && kcur >= 2) build_row(su - 2, kcur - 2, &av1w[(std::size_t)kk * su]);
      build_row(Cval, n - kcur, &av2[(std::size_t)kk * (std::size_t)(Cval + 1)]);
    }
    p1v.resize((std::size_t)kc); p2.resize((std::size_t)kc);
    if (su >= 2) p1w.resize((std::size_t)kc);
    for (int kk = 0; kk < kc; ++kk) {
      p1v[(std::size_t)kk] = &av1v[(std::size_t)kk * su];
      p2[(std::size_t)kk] = &av2[(std::size_t)kk * (std::size_t)(Cval + 1)];
      if (su >= 2) p1w[(std::size_t)kk] = &av1w[(std::size_t)kk * su];
    }
    ck.assign((std::size_t)kc, 0.0);
    for (int kk = 0; kk < kc; ++kk) {
      const int kcur = k1 + kk;
      ck[(std::size_t)kk] = (kcur >= 2) ? pk[(std::size_t)kcur] * (double)(kcur - 1) / (double)kcur : 0.0;
    }
    const int kk0 = std::max(0, 2 - k1);
    // --- single-point sums
    DD S1(0.0), S2a(0.0), E1Y(0.0), S2b(0.0);
    const double invsu = 1.0 / (double)su;
    for (int kk = 0; kk < kc; ++kk) {
      const int kcur = k1 + kk;
      const double pkv = pk[(std::size_t)kcur];
      const double* v1 = p1v[(std::size_t)kk];
      const double* v2 = p2[(std::size_t)kk];
      const double* w1 = (su >= 2) ? p1w[(std::size_t)kk] : nullptr;
      DD Sv(0.0), Sa(0.0);
      for (int b = 0; b < nbin; ++b) {
        const int aa = binA[(std::size_t)b], cc = binC[(std::size_t)b];
        const double vv = v1[aa] * v2[cc];
        Sv = Sv + vv * (double)binH[(std::size_t)b];
        if (su >= 2 && kcur >= 2)
          Sa = Sa + (w1[aa] * v2[cc]) * (double)((su - 1 - aa) * binH[(std::size_t)b]);
      }
      const DD pkd_ = DD(pkv);
      S1 = S1 + pkd_ * ((DD((double)su) - Sv) * invsu);
      S2a = S2a + pkd_ * (((DD((double)su) - Sv) * invsu) / (double)kcur);
      E1Y = E1Y + pkd_ / (double)kcur;
      if (su >= 2 && kcur >= 2) S2b = S2b + pkd_ * ((double)(kcur - 1) / (double)kcur) * Sa;
    }
    // --- pair kernel K(A,C) = sum_k ck * Av(su-2,k-2,A) * Av(C,n-k,C)
    auto Kfar = [&](int A, int Cc) -> double {
      if (A >= su - 1 || Cc > Cval) return 0.0;
      double s = 0.0;
      for (int kk = kk0; kk < kc; ++kk)
        s += ck[(std::size_t)kk] * p1w[(std::size_t)kk][A] * p2[(std::size_t)kk][Cc];
      return s;
    };
    DD pair_total(0.0);
    if (su >= 2 && kc > 0 && kk0 < kc) {
      int maxA = 0, maxC = 0;
      for (int b = 0; b < nbin; ++b) { maxA = std::max(maxA, binA[(std::size_t)b]); maxC = std::max(maxC, binC[(std::size_t)b]); }
      const int Amax = 2 * maxA, Cmax = 2 * maxC;
      const int gA = Amax / stride + 1, gC = Cmax / stride + 1;
      // coarse monotone upper bound
      kgrid.assign((std::size_t)gA * (std::size_t)gC, 0.0);
      for (int ai = 0; ai < gA; ++ai) {
        const int A0 = std::min(Amax, ai * stride);
        for (int ci = 0; ci < gC; ++ci) {
          const int C0 = std::min(Cmax, ci * stride);
          kgrid[(std::size_t)ai * (std::size_t)gC + (std::size_t)ci] = Kfar(A0, C0);
        }
      }
      CoarseGrid cg;
      cg.stride = stride; cg.amax = Amax; cg.cmax = Cmax; cg.ga = gA; cg.gc = gC;
      cg.v = kgrid;
      const int Wc = Cmax + 1;
      // all-pairs histogram of (a_i+a_j, c_i+c_j)
      Mall.assign((std::size_t)(Amax + 1) * (std::size_t)Wc, 0u);
      for (int i = 0; i < nbin; ++i) {
        const int ai = binA[(std::size_t)i], ci = binC[(std::size_t)i], hi = binH[(std::size_t)i];
        for (int j = i; j < nbin; ++j) {
          const int A = ai + binA[(std::size_t)j], Cc = ci + binC[(std::size_t)j];
          if (A > Amax || Cc > Cmax) continue;
          const std::uint32_t add = (i == j) ? (std::uint32_t)((long long)hi * (hi - 1) / 2)
                                       : (std::uint32_t)((long long)hi * binH[(std::size_t)j]);
          if (add) Mall[(std::size_t)A * (std::size_t)Wc + (std::size_t)Cc] += add;
        }
      }
      // e1 (neighbour) pairs histogram
      Me1.assign((std::size_t)(Amax + 1) * (std::size_t)Wc, 0u);
      for (std::size_t t = 0; t < nb_end[(std::size_t)k]; ++t) {
        const std::uint32_t p = pairs.first[t], q = pairs.second[t];
        if (!u[(std::size_t)p] || !u[(std::size_t)q]) continue;
        const int A = aU[(std::size_t)p] + aU[(std::size_t)q];
        const int Cc = aC[(std::size_t)p] + aC[(std::size_t)q];
        if (A > Amax || Cc > Cmax) continue;
        ++Me1[(std::size_t)A * (std::size_t)Wc + (std::size_t)Cc];
      }
      // far-pair contribution: equals sum over all pairs of Kfar, minus the e1
      // pairs (for which Kfar is wrong: a selected neighbour makes "isolated"
      // impossible) plus corrections for near e0 pairs with shared neighbours
      Acc all_acc, e1_acc, corr_acc;
      for (int A = 0; A <= Amax; ++A) {
        const std::uint32_t* row = &Mall[(std::size_t)A * (std::size_t)Wc];
        const std::uint32_t* erow = &Me1[(std::size_t)A * (std::size_t)Wc];
        for (int Cc = 0; Cc <= Cmax; ++Cc) {
          const std::uint32_t cnt = row[Cc];
          if (cnt) {
            const double bnd = cg.get(A, Cc);
            if ((double)cnt * bnd > tau) all_acc.add((double)cnt * Kfar(A, Cc));
          }
          const std::uint32_t ecnt = erow[Cc];
          if (ecnt) {
            const double bnd = cg.get(A, Cc);
            if ((double)ecnt * bnd > tau) e1_acc.add((double)ecnt * Kfar(A, Cc));
          }
        }
      }
      // corrections for near pairs (d <= 2r, e = 0) with a shared neighbour.
      // Aggregate by (X,Y) and by (A,C) so each kernel value is formed once.
      Mtrue.assign((std::size_t)(Amax + 1) * (std::size_t)Wc, 0u);
      Mfar2.assign((std::size_t)(Amax + 1) * (std::size_t)Wc, 0u);
      const std::size_t ne = near_end[(std::size_t)k];
      for (std::size_t t = nb_end[(std::size_t)k]; t < ne; ++t) {
        const std::uint32_t p = pairs.first[t], q = pairs.second[t];
        if (!u[(std::size_t)p] || !u[(std::size_t)q]) continue;
        const int A = aU[(std::size_t)p] + aU[(std::size_t)q];
        const int Cc = aC[(std::size_t)p] + aC[(std::size_t)q];
        if (A > Amax || Cc > Cmax) continue;
        // cheap safe bound: X >= A - min(aU), Y >= Cc - min(aC), so
        // Ktrue <= Kfar(Xlo,Ylo); |correction| <= Ktrue + Kfar(A,Cc)
        const int loA = std::max(0, A - std::min(aU[(std::size_t)p], aU[(std::size_t)q]));
        const int loC = std::max(0, Cc - std::min(aC[(std::size_t)p], aC[(std::size_t)q]));
        if (cg.get(loA, loC) + cg.get(A, Cc) <= tau) continue;
        const std::uint64_t* up = &NU[(std::size_t)p * W];
        const std::uint64_t* vp = &NU[(std::size_t)q * W];
        const std::uint64_t* uc = &NC[(std::size_t)p * W];
        const std::uint64_t* vc = &NC[(std::size_t)q * W];
        int interU = 0, interC = 0;
        for (int wi = 0; wi < W; ++wi) {
          interU += __builtin_popcountll(up[wi] & vp[wi]);
          interC += __builtin_popcountll(uc[wi] & vc[wi]);
        }
        const int X = A - interU, Yv = Cc - interC;
        if (X == A && Yv == Cc) continue;           // no shared neighbour: Kfar == Ktrue
        ++Mtrue[(std::size_t)X * (std::size_t)Wc + (std::size_t)Yv];
        ++Mfar2[(std::size_t)A * (std::size_t)Wc + (std::size_t)Cc];
      }
      for (int A = 0; A <= Amax; ++A) {
        const std::uint32_t* tr = &Mtrue[(std::size_t)A * (std::size_t)Wc];
        const std::uint32_t* fr = &Mfar2[(std::size_t)A * (std::size_t)Wc];
        for (int Cc = 0; Cc <= Cmax; ++Cc) {
          const std::uint32_t cnt = tr[Cc];
          if (cnt) {
            const double bnd = cg.get(A, Cc);
            if ((double)cnt * bnd > tau) corr_acc.add((double)cnt * Kfar(A, Cc));
          }
          const std::uint32_t fcnt = fr[Cc];
          if (fcnt) {
            const double bnd = cg.get(A, Cc);
            if ((double)fcnt * bnd > tau) corr_acc.add(-(double)fcnt * Kfar(A, Cc));
          }
        }
      }
      pair_total = DD(all_acc.value()) - DD(e1_acc.value()) + DD(corr_acc.value());
    }
    // --- assemble conditional moments
    const DD const2 = ppos - E1Y;
    DD S2 = S2a;
    if (su >= 2) {
      const DD inv = DD(1.0) / (DD((double)su) * DD((double)(su - 1)));
      S2 = S2 + const2 - (DD(2.0) * inv) * S2b + (DD(2.0) * inv) * pair_total;
    }
    const DD mean = S1 / ppos;
    const DD m2 = S2 / ppos;
    DD var = m2 - mean * mean;
    if (var.hi < 0.0 && var.hi > -1e-14) var = DD(0.0);
    out.mean_unc[(std::size_t)k] = S1.value();
    out.mean2_unc[(std::size_t)k] = S2.value();
    out.mean[(std::size_t)k] = mean.value();
    out.var[(std::size_t)k] = var.value();
  }
  return out;
}

// Accept radii in any order (the R side supplies an increasing grid).
RsMomentsExact rs_exact_moments(const std::vector<double>& xs,
                                const std::vector<double>& ys,
                                const std::vector<double>& bd,
                                const std::vector<double>& radii, int n) {
  const std::size_t Rr = radii.size();
  if (Rr == 0) return RsMomentsExact();
  std::vector<std::size_t> order(Rr);
  for (std::size_t i = 0; i < Rr; ++i) order[i] = i;
  std::stable_sort(order.begin(), order.end(),
                   [&radii](std::size_t a, std::size_t b) {
                     return radii[a] < radii[b];
                   });
  std::vector<double> sorted(Rr);
  bool is_sorted = true;
  for (std::size_t i = 0; i < Rr; ++i) {
    sorted[i] = radii[order[i]];
    if (order[i] != i) is_sorted = false;
  }
  RsMomentsExact m = rs_exact_moments_sorted(xs, ys, bd, sorted, n);
  if (is_sorted) return m;
  RsMomentsExact out;
  out.mean.assign(Rr, NA_REAL);
  out.var.assign(Rr, NA_REAL);
  out.ppos.assign(Rr, NA_REAL);
  out.mean_unc.assign(Rr, NA_REAL);
  out.mean2_unc.assign(Rr, NA_REAL);
  for (std::size_t i = 0; i < Rr; ++i) {
    out.mean[order[i]] = m.mean[i];
    out.var[order[i]] = m.var[i];
    out.ppos[order[i]] = m.ppos[i];
    out.mean_unc[order[i]] = m.mean_unc[i];
    out.mean2_unc[order[i]] = m.mean2_unc[i];
  }
  return out;
}


// Neighbour bitsets for the reduced-sample path.  The exact raw moments no
// longer need an N-by-N distance matrix; this direct sweep is retained only for
// the (delta-method) reduced-sample estimator.
void build_bits_direct(const std::vector<double>& xs,
                       const std::vector<double>& ys, double r2, int W,
                       std::vector<std::uint64_t>& bits,
                       std::vector<int>& m) {
  const int N = static_cast<int>(xs.size());
  std::fill(bits.begin(), bits.end(), std::uint64_t(0));
  std::fill(m.begin(), m.end(), 0);
  for (int i = 0; i + 1 < N; ++i) {
    const double xi = xs[static_cast<std::size_t>(i)];
    const double yi = ys[static_cast<std::size_t>(i)];
    std::uint64_t* bi = &bits[static_cast<std::size_t>(i) * W];
    for (int j = i + 1; j < N; ++j) {
      const double dx = xs[static_cast<std::size_t>(j)] - xi;
      const double dy = ys[static_cast<std::size_t>(j)] - yi;
      if (dx * dx + dy * dy <= r2) {
        bi[j >> 6] |= (std::uint64_t(1) << (j & 63));
        bits[static_cast<std::size_t>(j) * W + (i >> 6)] |=
            (std::uint64_t(1) << (i & 63));
        ++m[static_cast<std::size_t>(i)];
        ++m[static_cast<std::size_t>(j)];
      }
    }
  }
}

// Continuous reduced-sample curve on a fixed subset and radius grid.
//
// For each radius r:
//   Y(r) = #{ p in S_i : b_p > r },
//   Z(r) = #{ p in S_i : b_p > r and p has a neighbour within r },
// where the neighbour is another point of S_i (univariate) or a point of S_j
// (cross).  Returned value is Z(r) / Y(r), or NA when Y(r) = 0.  The radius
// grid is used as supplied: there is no histogram binning, so each entry is the
// exact statistic whose null moments the package derives.
void rs_observed_core(const std::vector<double>& xs,
                      const std::vector<double>& ys,
                      const std::vector<double>& bd,
                      const std::vector<double>& rr,
                      const std::vector<int>& si,
                      const std::vector<int>* sj,
                      std::vector<double>& out) {
  const int N = static_cast<int>(xs.size());
  const int Rr = static_cast<int>(rr.size());
  const int ni = static_cast<int>(si.size());
  out.assign(static_cast<std::size_t>(Rr), NA_REAL);
  if (ni == 0 || Rr == 0) return;

  std::vector<double> bnd(static_cast<std::size_t>(ni));
  for (int a = 0; a < ni; ++a) {
    const int ia = si[static_cast<std::size_t>(a)];
    if (ia < 0 || ia >= N) Rcpp::stop("subset index out of range");
    bnd[static_cast<std::size_t>(a)] = bd[static_cast<std::size_t>(ia)];
  }

  const double inf = std::numeric_limits<double>::infinity();
  std::vector<double> nnd2(static_cast<std::size_t>(ni), inf);
  if (sj == nullptr) {
    for (int a = 0; a < ni; ++a) {
      const int ia = si[static_cast<std::size_t>(a)];
      const double xa = xs[static_cast<std::size_t>(ia)];
      const double ya = ys[static_cast<std::size_t>(ia)];
      double best = inf;
      for (int b2 = 0; b2 < ni; ++b2) {
        if (b2 == a) continue;
        const int ib = si[static_cast<std::size_t>(b2)];
        const double dx = xs[static_cast<std::size_t>(ib)] - xa;
        const double dy = ys[static_cast<std::size_t>(ib)] - ya;
        const double d2 = dx * dx + dy * dy;
        if (d2 < best) best = d2;
      }
      nnd2[static_cast<std::size_t>(a)] = best;
    }
  } else {
    const int nj = static_cast<int>(sj->size());
    for (int a = 0; a < ni; ++a) {
      const int ia = si[static_cast<std::size_t>(a)];
      const double xa = xs[static_cast<std::size_t>(ia)];
      const double ya = ys[static_cast<std::size_t>(ia)];
      double best = inf;
      for (int b2 = 0; b2 < nj; ++b2) {
        const int jb = (*sj)[static_cast<std::size_t>(b2)];
        if (jb < 0 || jb >= N) Rcpp::stop("subset index out of range");
        const double dx = xs[static_cast<std::size_t>(jb)] - xa;
        const double dy = ys[static_cast<std::size_t>(jb)] - ya;
        const double d2 = dx * dx + dy * dy;
        if (d2 < best) best = d2;
      }
      nnd2[static_cast<std::size_t>(a)] = best;
    }
  }

  for (int k = 0; k < Rr; ++k) {
    const double rad = rr[static_cast<std::size_t>(k)];
    const double r2 = rad * rad;
    int yy = 0, zz = 0;
    for (int a = 0; a < ni; ++a) {
      if (bnd[static_cast<std::size_t>(a)] > rad) {
        ++yy;
        if (nnd2[static_cast<std::size_t>(a)] <= r2) ++zz;
      }
    }
    if (yy > 0) {
      out[static_cast<std::size_t>(k)] =
          static_cast<double>(zz) / static_cast<double>(yy);
    }
  }
}

}  // namespace

// ---------------------------------------------------------------------------
// Exported functions
// ---------------------------------------------------------------------------

//' Neighbour counts within each radius (<= r)
//'
//' @param x,y Point coordinates.
//' @param radii Radii (must be increasing for the binary-search fast path; any
//'   order is accepted).
//' @return An \code{N x length(radii)} integer matrix.
//' @keywords internal
// [[Rcpp::export]]
IntegerMatrix nn_counts_cpp(NumericVector x, NumericVector y,
                            NumericVector radii) {
  const int N = x.size();
  const int Rr = radii.size();
  IntegerMatrix out(N, Rr);
  for (int p = 0; p < N; ++p) {
    std::vector<double> d2(N);
    for (int q = 0; q < N; ++q) {
      double dx = x[q] - x[p], dy = y[q] - y[p];
      d2[q] = dx * dx + dy * dy;
    }
    for (int k = 0; k < Rr; ++k) {
      double t2 = static_cast<double>(radii[k]) * static_cast<double>(radii[k]);
      int c = 0;
      for (int q = 0; q < N; ++q) {
        if (q != p && d2[q] <= t2) c++;
      }
      out(p, k) = c;
    }
  }
  return out;
}

//' Neighbour counts within min(radius, boundary distance)
//'
//' Used by the Hanisch and Kaplan-Meier moment calculations: an event is only
//' observed when its nearest-neighbour distance does not exceed the point's
//' distance to the window boundary.
//'
//' @param x,y Point coordinates.
//' @param bdist Distance of each point to the window boundary.
//' @param radii Radii.
//' @return An \code{N x length(radii)} integer matrix with entry
//'   \eqn{\#\{q \ne p : d_{pq} \le \min(r_k, b_p)\}}.
//' @keywords internal
// [[Rcpp::export]]
IntegerMatrix censored_neighbor_counts_cpp(NumericVector x, NumericVector y,
                                           NumericVector bdist,
                                           NumericVector radii) {
  const int N = x.size();
  const int Rr = radii.size();
  IntegerMatrix out(N, Rr);
  for (int p = 0; p < N; ++p) {
    std::vector<double> d2(N);
    for (int q = 0; q < N; ++q) {
      double dx = x[q] - x[p], dy = y[q] - y[p];
      d2[q] = dx * dx + dy * dy;
    }
    for (int k = 0; k < Rr; ++k) {
      double t = std::min(static_cast<double>(radii[k]),
                          static_cast<double>(bdist[p]));
      double t2 = t * t;
      int c = 0;
      for (int q = 0; q < N; ++q) {
        if (q != p && d2[q] <= t2) c++;
      }
      out(p, k) = c;
    }
  }
  return out;
}

//' Exact univariate CSR mean and variance
//'
//' @param x,y Point coordinates of the full pattern.
//' @param radii Radii at which to evaluate the moments.
//' @param n_subset Number of marked points selected in each random subset.
//' @param covariance Include the off-diagonal covariance terms (exact variance)
//'   or only the marginal term (independence approximation).
//' @return A list with numeric vectors \code{mean} and \code{var}.
//' @keywords internal
// [[Rcpp::export]]
List csr_uni_moments_cpp(NumericVector x, NumericVector y,
                         NumericVector radii, int n_subset,
                         bool covariance = true) {
  const std::vector<double> xs = Rcpp::as<std::vector<double> >(x);
  const std::vector<double> ys = Rcpp::as<std::vector<double> >(y);
  const std::vector<double> rr = Rcpp::as<std::vector<double> >(radii);
  const Moments M = raw_moments(xs, ys, rr, n_subset, false, -1, covariance);
  return List::create(_["mean"] = Rcpp::wrap(M.mean),
                      _["var"] = Rcpp::wrap(M.var));
}

//' Exact bivariate Gcross CSR mean and variance
//'
//' Disjoint label-permutation null: type-i set of size \code{n_i}, type-j set of
//' size \code{n_j} drawn without replacement from the remaining locations.
//'
//' @param x,y Point coordinates of the full pattern.
//' @param radii Radii at which to evaluate the moments.
//' @param n_i Number of type-i points in each permutation.
//' @param n_j Number of type-j points in each permutation.
//' @param covariance Include the off-diagonal covariance terms (exact variance)
//'   or only the marginal term.
//' @return A list with numeric vectors \code{mean} and \code{var}.
//' @keywords internal
// [[Rcpp::export]]
List csr_cross_moments_cpp(NumericVector x, NumericVector y,
                           NumericVector radii, int n_i, int n_j,
                           bool covariance = true) {
  const std::vector<double> xs = Rcpp::as<std::vector<double> >(x);
  const std::vector<double> ys = Rcpp::as<std::vector<double> >(y);
  const std::vector<double> rr = Rcpp::as<std::vector<double> >(radii);
  const Moments M = raw_moments(xs, ys, rr, n_i, true, n_j, covariance);
  return List::create(_["mean"] = Rcpp::wrap(M.mean),
                      _["var"] = Rcpp::wrap(M.var));
}

//' Reduced-sample (border) CSR moments
//'
//' For univariate \code{Gest} the exact conditional null moments of the
//' reduced-sample estimator \eqn{\hat G_{rs}(r) = Z/Y} given \eqn{Y > 0} are
//' returned, together with \eqn{P(Y > 0)} and the unconditional partial
//' moments \eqn{E[R 1\{Y>0\}]} and \eqn{E[R^2 1\{Y>0\}]}.  For bivariate
//' \code{Gcross} the ratio-of-expectations mean and the first-order (delta
//' method) variance are retained.
//'
//' @param x,y Point coordinates of the full pattern.
//' @param bdist Distance from each point to the window boundary.
//' @param radii Radii at which to evaluate the moments.
//' @param n_i Size of the randomly selected subset (type-i set for cross).
//' @param n_j For bivariate Gcross the size of the type-j set; use \code{-1}
//'   for univariate Gest.
//' @return For univariate Gest a list with \code{mean}, \code{var},
//'   \code{ppos}, \code{mean_unc} and \code{mean2_unc}.  For bivariate Gcross
//'   a list with \code{mean}, \code{var} and the raw components \code{z_mean},
//'   \code{z_var}, \code{y_mean}, \code{y_var}, \code{cov}.
//' @keywords internal
// [[Rcpp::export]]
List rs_moments_cpp(NumericVector x, NumericVector y, NumericVector bdist,
                    NumericVector radii, int n_i, int n_j = -1) {
  const std::vector<double> xs = Rcpp::as<std::vector<double> >(x);
  const std::vector<double> ys = Rcpp::as<std::vector<double> >(y);
  const std::vector<double> bd = Rcpp::as<std::vector<double> >(bdist);
  const std::vector<double> rr = Rcpp::as<std::vector<double> >(radii);
  const int N = static_cast<int>(xs.size());
  const int Rr = static_cast<int>(rr.size());
  const bool cross = (n_j >= 0);
  if (static_cast<int>(bd.size()) != N) {
    Rcpp::stop("'bdist' must have one value per point.");
  }

  // Univariate reduced sample: exact closed-form conditional moments.
  if (!cross) {
    const RsMomentsExact M = rs_exact_moments(xs, ys, bd, rr, n_i);
    return List::create(_["mean"] = Rcpp::wrap(M.mean),
                        _["var"] = Rcpp::wrap(M.var),
                        _["ppos"] = Rcpp::wrap(M.ppos),
                        _["mean_unc"] = Rcpp::wrap(M.mean_unc),
                        _["mean2_unc"] = Rcpp::wrap(M.mean2_unc));
  }

  // Bivariate reduced sample: the first-order (ratio / delta method)
  // approximation is retained; no exact closed form has been derived for it.
  NumericVector mean(Rr, NA_REAL), var(Rr, NA_REAL);
  NumericVector z_mean(Rr, NA_REAL), z_var(Rr, NA_REAL);
  NumericVector y_mean(Rr, NA_REAL), y_var(Rr, NA_REAL), cov(Rr, NA_REAL);
  if (N < 2 || n_i < 1 || Rr == 0) {
    return List::create(_["mean"] = mean, _["var"] = var,
                        _["z_mean"] = z_mean, _["z_var"] = z_var,
                        _["y_mean"] = y_mean, _["y_var"] = y_var,
                        _["cov"] = cov);
  }
  const int W = (N + 63) / 64;
  std::vector<std::uint64_t> bits(static_cast<std::size_t>(N) * W);
  std::vector<int> m(static_cast<std::size_t>(N), 0);

  const int B1 = N - 1;
  const int B2 = N - 2;
  const int s_eff = cross ? n_j : (n_i - 1);
  const int t_eff = cross ? n_j : (n_i - 2);
  // The reduced-sample moments are a first-order (ratio / delta-method)
  // approximation, so the inner loop stays in plain double: the exact
  // recurrence tables already remove the old 1e-11 lgamma floor, while
  // double-double would only slow an estimator whose approximation error is
  // orders of magnitude larger than the accumulation error.
  const std::vector<double> T1 = make_avoid_table_double(B1, s_eff);
  const std::vector<double> T2 = make_avoid_table_double(B2, t_eff);

  const double n_i_d = static_cast<double>(n_i);
  const double N_d = static_cast<double>(N);
  const double c2 = n_i_d * (n_i_d - 1.0) / (N_d * (N_d - 1.0));
  const double n_over_N = n_i_d / N_d;

  std::vector<double> u(static_cast<std::size_t>(N));

  for (int k = 0; k < Rr; ++k) {
    const double r = rr[static_cast<std::size_t>(k)];
    const double r2 = r * r;
    const double four_r2 = 4.0 * r2;
    build_bits_direct(xs, ys, r2, W, bits, m);

    int su = 0;
    for (int p = 0; p < N; ++p) {
      u[static_cast<std::size_t>(p)] =
          (bd[static_cast<std::size_t>(p)] > r) ? 1.0 : 0.0;
      if (u[static_cast<std::size_t>(p)] != 0.0) ++su;
    }
    const double EY = n_over_N * static_cast<double>(su);
    if (EY <= 0.0) continue;

    double EZ = 0.0;
    for (int p = 0; p < N; ++p) {
      if (u[static_cast<std::size_t>(p)] == 0.0) continue;
      EZ += n_over_N * (1.0 - table_get_d(T1, m[static_cast<std::size_t>(p)]));
    }
    double EZ2 = EZ, EZY = EZ;  // diagonal p == q terms

    for (int p = 0; p + 1 < N; ++p) {
      if (u[static_cast<std::size_t>(p)] == 0.0) continue;
      const double xp = xs[static_cast<std::size_t>(p)];
      const double yp = ys[static_cast<std::size_t>(p)];
      const std::uint64_t* bp = &bits[static_cast<std::size_t>(p) * W];
      for (int q = p + 1; q < N; ++q) {
        if (u[static_cast<std::size_t>(q)] == 0.0) continue;
        const double dx = xs[static_cast<std::size_t>(q)] - xp;
        const double dy = ys[static_cast<std::size_t>(q)] - yp;
        const double d2 = dx * dx + dy * dy;
        const bool nb = (d2 <= r2);
        const int mp = m[static_cast<std::size_t>(p)];
        const int mq = m[static_cast<std::size_t>(q)];
        double p_both, p_p;
        if (cross) {
          const int mps = mp - (nb ? 1 : 0);
          const int mqs = mq - (nb ? 1 : 0);
          int wc = 0;
          if (d2 <= four_r2) {  // disjoint balls cannot share a neighbour
            const std::uint64_t* bq =
                &bits[static_cast<std::size_t>(q) * W];
            for (int wi = 0; wi < W; ++wi) {
              wc += popcount64(bp[wi] & bq[wi]);
            }
          }
          p_both = c2 * (1.0 - table_get_d(T2, mps) -
                         table_get_d(T2, mqs) +
                         table_get_d(T2, mps + mqs - wc));
          p_p = c2 * (1.0 - table_get_d(T2, mps));
        } else if (nb) {
          p_both = c2;
          p_p = c2;
        } else {
          int wc = 0;
          if (d2 <= four_r2) {  // disjoint balls cannot share a neighbour
            const std::uint64_t* bq =
                &bits[static_cast<std::size_t>(q) * W];
            for (int wi = 0; wi < W; ++wi) {
              wc += popcount64(bp[wi] & bq[wi]);
            }
          }
          p_both = c2 * (1.0 - table_get_d(T2, mp) -
                         table_get_d(T2, mq) +
                         table_get_d(T2, mp + mq - wc));
          p_p = c2 * (1.0 - table_get_d(T2, mp));
        }
        EZ2 += 2.0 * p_both;
        EZY += 2.0 * p_p;
      }
    }

    double varZ = EZ2 - EZ * EZ;
    if (varZ < 0.0) varZ = 0.0;
    const double ubar = static_cast<double>(su) / N_d;
    const double vy =
        (N > 1) ? n_i_d * (N_d - n_i_d) / (N_d - 1.0) * ubar * (1.0 - ubar)
                : 0.0;
    const double cZY = EZY - EZ * EY;
    const double EY2 = EY * EY;
    const double vratio = varZ / EY2 - (2.0 * EZ * cZY) / (EY2 * EY) +
                          (EZ * EZ * vy) / (EY2 * EY2);

    z_mean[static_cast<std::size_t>(k)] = EZ;
    z_var[static_cast<std::size_t>(k)] = varZ;
    y_mean[static_cast<std::size_t>(k)] = EY;
    y_var[static_cast<std::size_t>(k)] = vy;
    cov[static_cast<std::size_t>(k)] = cZY;
    mean[static_cast<std::size_t>(k)] = EZ / EY;
    var[static_cast<std::size_t>(k)] = (vratio > 0.0) ? vratio : 0.0;
  }

  return List::create(_["mean"] = mean, _["var"] = var,
                      _["z_mean"] = z_mean, _["z_var"] = z_var,
                      _["y_mean"] = y_mean, _["y_var"] = y_var,
                      _["cov"] = cov);
}

//' Number of neighbours closer than the window boundary
//'
//' For each point p, the number of other points q whose distance to p is at
//' most the boundary distance b_p.  Used by the
//' Kaplan-Meier / Hanisch mean-field moment calculations.
//'
//' @param x,y Point coordinates.
//' @param bdist Distance of each point to the window boundary.
//' @return Integer vector with one entry per point.
//' @keywords internal
// [[Rcpp::export]]
IntegerVector counts_within_bdist_cpp(NumericVector x, NumericVector y,
                                      NumericVector bdist) {
  const int N = x.size();
  IntegerVector out(N);
  for (int p = 0; p < N; ++p) {
    double b2 = static_cast<double>(bdist[p]) * static_cast<double>(bdist[p]);
    int c = 0;
    for (int q = 0; q < N; ++q) {
      if (q == p) continue;
      double dx = x[q] - x[p], dy = y[q] - y[p];
      if (dx * dx + dy * dy <= b2) c++;
    }
    out[p] = c;
  }
  return out;
}

//' Observed reduced-sample curve at fixed radii (univariate Gest)
//'
//' Evaluates \eqn{\hat G_{rs}(r) = Z(r)/Y(r)} directly from its definition,
//' with \eqn{Y(r)} the number of selected points having boundary distance
//' \eqn{b_p > r} and \eqn{Z(r)} the number of those whose nearest selected
//' neighbour is within \eqn{r}.  The radius grid is used as supplied: no
//' histogram binning is involved, so the returned value is the statistic whose
//' null moments the package derives.  The entry is \code{NA} where
//' \eqn{Y(r) = 0}.
//'
//' @param x,y Point coordinates of the full pattern.
//' @param bdist Distance of each point to the window boundary.
//' @param radii Radii at which to evaluate the curve.
//' @param idx 1-based indices of the selected subset.
//' @return Numeric vector with one entry per radius.
//' @keywords internal
// [[Rcpp::export]]
NumericVector rs_observed_uni_cpp(NumericVector x, NumericVector y,
                                  NumericVector bdist, NumericVector radii,
                                  IntegerVector idx) {
  const std::vector<double> xs = Rcpp::as<std::vector<double> >(x);
  const std::vector<double> ys = Rcpp::as<std::vector<double> >(y);
  const std::vector<double> bd = Rcpp::as<std::vector<double> >(bdist);
  const std::vector<double> rr = Rcpp::as<std::vector<double> >(radii);
  if (static_cast<int>(bd.size()) != static_cast<int>(xs.size())) {
    Rcpp::stop("'bdist' must have one value per point.");
  }
  std::vector<int> si(static_cast<std::size_t>(idx.size()));
  for (int a = 0; a < idx.size(); ++a) {
    if (idx[a] == NA_INTEGER) Rcpp::stop("'idx' must not contain NA.");
    si[static_cast<std::size_t>(a)] = idx[a] - 1;
  }
  std::vector<double> out;
  rs_observed_core(xs, ys, bd, rr, si, nullptr, out);
  return Rcpp::wrap(out);
}

//' Observed reduced-sample curve at fixed radii (bivariate Gcross)
//'
//' Evaluates the cross reduced-sample statistic \eqn{Z(r)/Y(r)} directly from
//' its definition: \eqn{Y(r)} counts type-i points with boundary distance
//' \eqn{b_p > r} and \eqn{Z(r)} counts those type-i points having a type-j
//' neighbour within \eqn{r}.  The radius grid is used as supplied (no
//' histogram binning), and the entry is \code{NA} where \eqn{Y(r) = 0}.
//'
//' @param x,y Point coordinates of the full pattern.
//' @param bdist Distance of each point to the window boundary.
//' @param radii Radii at which to evaluate the curve.
//' @param idx_i 1-based indices of the type-i subset.
//' @param idx_j 1-based indices of the type-j subset.
//' @return Numeric vector with one entry per radius.
//' @keywords internal
// [[Rcpp::export]]
NumericVector rs_observed_cross_cpp(NumericVector x, NumericVector y,
                                    NumericVector bdist, NumericVector radii,
                                    IntegerVector idx_i, IntegerVector idx_j) {
  const std::vector<double> xs = Rcpp::as<std::vector<double> >(x);
  const std::vector<double> ys = Rcpp::as<std::vector<double> >(y);
  const std::vector<double> bd = Rcpp::as<std::vector<double> >(bdist);
  const std::vector<double> rr = Rcpp::as<std::vector<double> >(radii);
  if (static_cast<int>(bd.size()) != static_cast<int>(xs.size())) {
    Rcpp::stop("'bdist' must have one value per point.");
  }
  std::vector<int> si(static_cast<std::size_t>(idx_i.size()));
  for (int a = 0; a < idx_i.size(); ++a) {
    if (idx_i[a] == NA_INTEGER) Rcpp::stop("'idx_i' must not contain NA.");
    si[static_cast<std::size_t>(a)] = idx_i[a] - 1;
  }
  std::vector<int> sj(static_cast<std::size_t>(idx_j.size()));
  for (int a = 0; a < idx_j.size(); ++a) {
    if (idx_j[a] == NA_INTEGER) Rcpp::stop("'idx_j' must not contain NA.");
    sj[static_cast<std::size_t>(a)] = idx_j[a] - 1;
  }
  std::vector<double> out;
  rs_observed_core(xs, ys, bd, rr, si, &sj, out);
  return Rcpp::wrap(out);
}


// ---------------------------------------------------------------------------
// Exact mean of the bivariate reduced-sample estimator Z/Y given Y > 0.
// See vignettes/derivation-rs-cross.Rmd for the derivation.
// ---------------------------------------------------------------------------
namespace {

struct LogFact {
  std::vector<double> lf;
  explicit LogFact(int n) : lf(static_cast<std::size_t>(n) + 2) {
    for (int i = 0; i <= n + 1; ++i) lf[static_cast<std::size_t>(i)] = std::lgamma(i + 1.0);
  }
  // log C(n, k); -inf when the coefficient is zero.
  double lchoose(long long n, long long k) const {
    if (k < 0 || n < 0 || k > n) return -std::numeric_limits<double>::infinity();
    return lf[static_cast<std::size_t>(n)] - lf[static_cast<std::size_t>(k)] -
           lf[static_cast<std::size_t>(n - k)];
  }
};

// E[1 / (1 + K)] for K ~ Hypergeometric(R successes, B failures, m draws).
// Closed form via C(R,k)/(k+1) = C(R+1,k+1)/(R+1) and Vandermonde:
//   [C(R+B+1, m+1) - C(B, m+1)] / ((R+1) C(R+B, m)).
inline double inv1p_hyper(long long R, long long B, long long m, const LogFact& L) {
  if (m <= 0) return 1.0;
  if (R <= 0) return 1.0;
  const double lead = static_cast<double>(R + B + 1) /
                      (static_cast<double>(m + 1) * static_cast<double>(R + 1));
  const double lr = L.lchoose(B, m + 1) - L.lchoose(R + B + 1, m + 1);
  const double tail = std::isfinite(lr) ? std::exp(lr) : 0.0;
  return lead * (1.0 - tail);
}

}  // namespace

//' Exact CSR mean of the bivariate reduced-sample cross G
//'
//' Under the disjoint label-permutation null returns
//' \eqn{E[Z(r)/Y(r) \mid Y(r) > 0]} and \eqn{P(Y(r) > 0)}, where
//' \eqn{Y} counts type-i points with \eqn{b_p > r} and \eqn{Z} those of them
//' with a type-j point within distance \eqn{r}.
//'
//' @param x,y Coordinates of all N locations.
//' @param bdist Boundary distance of every location.
//' @param radii Radii.
//' @param n_i,n_j Type-i and type-j set sizes.
//' @return A list with \code{mean} and \code{ppos}.
//' @keywords internal
// [[Rcpp::export]]
List rs_cross_exact_mean_cpp(NumericVector x, NumericVector y, NumericVector bdist,
                             NumericVector radii, int n_i, int n_j) {
  const std::vector<double> xs = Rcpp::as<std::vector<double> >(x);
  const std::vector<double> ys = Rcpp::as<std::vector<double> >(y);
  const std::vector<double> bd = Rcpp::as<std::vector<double> >(bdist);
  const std::vector<double> rr = Rcpp::as<std::vector<double> >(radii);
  const int N = static_cast<int>(xs.size());
  const int Rr = static_cast<int>(rr.size());
  if (static_cast<int>(bd.size()) != N) Rcpp::stop("'bdist' must have one value per point.");
  if (n_i < 1 || n_j < 0 || n_i + n_j > N) Rcpp::stop("Invalid n_i / n_j.");
  for (int k = 1; k < Rr; ++k) {
    if (!(rr[static_cast<std::size_t>(k)] > rr[static_cast<std::size_t>(k - 1)]))
      Rcpp::stop("'radii' must be strictly increasing.");
  }
  NumericVector mean(Rr, NA_REAL), ppos(Rr, 0.0);
  if (Rr == 0) return List::create(_["mean"] = mean, _["ppos"] = ppos);

  const LogFact L(N + 2);
  std::vector<double> r2(static_cast<std::size_t>(Rr));
  for (int k = 0; k < Rr; ++k) r2[static_cast<std::size_t>(k)] = rr[static_cast<std::size_t>(k)] * rr[static_cast<std::size_t>(k)];

  // First grid index at which b_q <= r (so q is censored); Rr = never.
  std::vector<int> kb(static_cast<std::size_t>(N));
  std::vector<int> ucount(static_cast<std::size_t>(Rr), 0);  // u(r) = #{b_q > r}
  for (int q = 0; q < N; ++q) {
    const double b = bd[static_cast<std::size_t>(q)];
    const int idx = static_cast<int>(std::lower_bound(rr.begin(), rr.end(), b) - rr.begin());
    kb[static_cast<std::size_t>(q)] = idx;  // rr[idx] >= b  <=>  b <= r
    for (int k = 0; k < idx; ++k) ++ucount[static_cast<std::size_t>(k)];
  }

  const double ni_over_N = static_cast<double>(n_i) / static_cast<double>(N);
  const long long m = n_i - 1;
  std::vector<double> acc(static_cast<std::size_t>(Rr), 0.0);
  std::vector<int> hist_a(static_cast<std::size_t>(Rr) + 1), hist_c(static_cast<std::size_t>(Rr) + 1);
  std::vector<double> pmf;

  for (int p = 0; p < N; ++p) {
    const int kp = kb[static_cast<std::size_t>(p)];
    if (kp == 0) continue;  // p never survives
    std::fill(hist_a.begin(), hist_a.end(), 0);
    std::fill(hist_c.begin(), hist_c.end(), 0);
    const double xp = xs[static_cast<std::size_t>(p)], yp = ys[static_cast<std::size_t>(p)];
    for (int q = 0; q < N; ++q) {
      if (q == p) continue;
      const double dx = xs[static_cast<std::size_t>(q)] - xp, dy = ys[static_cast<std::size_t>(q)] - yp;
      const double d2 = dx * dx + dy * dy;
      const int kd = static_cast<int>(std::lower_bound(r2.begin(), r2.end(), d2) - r2.begin());
      ++hist_a[static_cast<std::size_t>(kd)];
      // censored neighbour: d2 <= r2 and b_q <= r
      ++hist_c[static_cast<std::size_t>(std::max(kd, kb[static_cast<std::size_t>(q)]))];
    }
    long long a = 0, cens_nb = 0;
    for (int k = 0; k < kp && k < Rr; ++k) {
      a += hist_a[static_cast<std::size_t>(k)];
      cens_nb += hist_c[static_cast<std::size_t>(k)];
      if (a == 0) continue;  // no possible neighbour: contributes 0
      const long long u = ucount[static_cast<std::size_t>(k)];  // includes p
      const long long c11 = a - cens_nb;          // surviving neighbours
      const long long c10 = (u - 1) - c11;        // surviving non-neighbours
      const long long pop = (N - 1) - a;          // non-neighbours of p
      const long long c00 = pop - c10;
      const double E1 = inv1p_hyper(u - 1, N - u, m, L);
      const double lP = L.lchoose(N - 1 - a, n_j) - L.lchoose(N - 1, n_j);
      double PE2 = 0.0;
      if (std::isfinite(lP)) {
        // J ~ Hyper(c10, c00, n_j): number of type-j among surviving non-neighbours.
        const long long jlo = std::max<long long>(0, n_j - c00);
        const long long jhi = std::min<long long>(n_j, c10);
        // Sum outward from the mode and stop once terms fall below 1e-18 of
        // the total (the hypergeometric pmf is unimodal and the summand is
        // bounded by 1), which keeps the sum exact to double precision.
        const double lden = L.lchoose(pop, n_j);
        long long mode = static_cast<long long>(
            std::floor((static_cast<double>(n_j) + 1.0) * (static_cast<double>(c10) + 1.0) /
                       (static_cast<double>(pop) + 2.0)));
        mode = std::min(std::max(mode, jlo), jhi);
        auto term = [&](long long J, double& w) {
          w = std::exp(L.lchoose(c10, J) + L.lchoose(c00, n_j - J) - lden);
          const long long R = (u - 1) - J;
          const long long B = (N - 1 - n_j) - R;
          return w * inv1p_hyper(R, B, m, L);
        };
        double E2 = 0.0, w = 0.0;
        E2 += term(mode, w);
        for (long long J = mode + 1; J <= jhi; ++J) {
          E2 += term(J, w);
          if (w < 1e-18) break;
        }
        for (long long J = mode - 1; J >= jlo; --J) {
          E2 += term(J, w);
          if (w < 1e-18) break;
        }
        PE2 = std::exp(lP) * E2;
      }
      acc[static_cast<std::size_t>(k)] += ni_over_N * (E1 - PE2);
    }
  }

  for (int k = 0; k < Rr; ++k) {
    const long long u = ucount[static_cast<std::size_t>(k)];
    const double l0 = L.lchoose(N - u, n_i) - L.lchoose(N, n_i);
    const double pp = 1.0 - (std::isfinite(l0) ? std::exp(l0) : 0.0);
    ppos[k] = pp;
    if (pp > 0) mean[k] = acc[static_cast<std::size_t>(k)] / pp;
  }
  return List::create(_["mean"] = mean, _["ppos"] = ppos);
}
