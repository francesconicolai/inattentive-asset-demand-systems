// =============================================================================
// Attentive Asset Demand - exact capacity-clearing cutoff kernels (Rcpp)
// File: code/analysis/_exact_cutoff.cpp   (compiled by _exact_cutoff_lib.R)
//
// Rows are sorted by fund-quarter; start[j] .. start[j+1]-1 (0-based) are the
// rows of fund-quarter j. For every row:
//   w   IPW weight            isR  1 = incumbent (D_l1 = 1), 0 = unheld
//   u   score index           a    phi (unheld) or mu (incumbent)
//   q = plogis(u + g_j)
//   p = a q              (unheld)
//   p = (1 - a) + a q    (incumbent)
// Capacity clearing in fund-quarter j:  sum_i w_i p_i = sum_{i in R} w_i,
// i.e. F_j(g) = sum_i w_i a_i (q_i - isR_i) = 0 (strictly increasing in g).
// =============================================================================
#include <Rcpp.h>
#include <cmath>
#include <vector>
#include <algorithm>
using namespace Rcpp;

static inline double plogis_(double x) {
  if (x >= 0) return 1.0 / (1.0 + std::exp(-x));
  double e = std::exp(x);
  return e / (1.0 + e);
}

static inline double F_group(int s0, int s1, const double* w, const int* isR,
                             const double* u, const double* a, double g, double* Fp) {
  double F = 0.0, d = 0.0;
  for (int i = s0; i < s1; ++i) {
    double q = plogis_(u[i] + g);
    double wa = w[i] * a[i];
    F += wa * (q - (double) isR[i]);
    d += wa * q * (1.0 - q);
  }
  if (Fp) *Fp = d;
  return F;
}

// Safeguarded Newton (bracket [-50, 50], bisection fallback) for every fund-quarter.
// [[Rcpp::export]]
List ec_solve(IntegerVector start, NumericVector w, IntegerVector isR, NumericVector u,
              NumericVector a, NumericVector g0, double tol, int maxit) {
  const int G = start.size() - 1;
  NumericVector g(G), resid(G);
  IntegerVector iters(G);
  const double* pw = w.begin(); const int* pr = isR.begin();
  const double* pu = u.begin(); const double* pa = a.begin();
  for (int j = 0; j < G; ++j) {
    const int s0 = start[j], s1 = start[j + 1];
    double lo = -50.0, hi = 50.0;
    double gg = (j < g0.size()) ? g0[j] : 0.0;
    if (!std::isfinite(gg) || gg <= lo || gg >= hi) gg = 0.0;
    int it = 0;
    for (it = 0; it < maxit; ++it) {
      double Fp = 0.0;
      double F = F_group(s0, s1, pw, pr, pu, pa, gg, &Fp);
      if (std::fabs(F) < tol) break;
      if (F < 0.0) lo = gg; else hi = gg;
      double gn = (Fp > 1e-300) ? gg - F / Fp : 0.5 * (lo + hi);
      if (!std::isfinite(gn) || gn <= lo || gn >= hi) gn = 0.5 * (lo + hi);
      if (hi - lo < 1e-13) { gg = gn; break; }
      gg = gn;
    }
    g[j] = gg;
    resid[j] = F_group(s0, s1, pw, pr, pu, pa, gg, nullptr);
    iters[j] = it;
  }
  return List::create(_["g"] = g, _["resid"] = resid, _["iter"] = iters);
}

// Weighted negative log-likelihood at given cutoffs g, per fund-quarter log-loss,
// capacity residuals and (optionally) the per-row IFT-adjusted score pieces.
// caseR (incumbent rows only; 0 elsewhere) reveals the waking state from trading
// (B04): 0 = marginal likelihood P(D), 1 = exit (awake, a(1-q)), 2 = kept and
// re-traded (awake, a q), 3 = kept untouched (asleep, 1-a). Pass all zeros for the
// marginal model (holdout evaluation, M1, M1-Rich).
//   dq_i = direct derivative of the row log-lik wrt the score index (via q)
//   da_i = direct derivative wrt logit(a_i)
//   lambda_j = sum_i dq_i / sum_i w_i a_i q_i (1 - q_i)   (cutoff g_j enters via q)
//   gu_i = dq_i - lambda_j w_i a_i q_i (1 - q_i)
//   ga_i = da_i - lambda_j w_i (q_i - isR_i) a_i (1 - a_i)
// Marginal rows: dq = dl a q (1 - q), da = dl (q - isR) a (1 - a), dl = w (D - p)/(p(1-p)),
// which reproduces the previous kernel exactly.
// gu and ga are derivatives of the LOG-likelihood (not of the NLL).
// [[Rcpp::export]]
List ec_lik(IntegerVector start, NumericVector w, NumericVector D, IntegerVector isR,
            NumericVector u, NumericVector a, NumericVector g, bool want_grad, bool want_p,
            IntegerVector caseR) {
  const int G = start.size() - 1;
  const R_xlen_t N = w.size();
  const bool has_case = caseR.size() == N;
  NumericVector ll_fq(G), cap(G);
  NumericVector gu(want_grad ? N : 0), ga(want_grad ? N : 0);
  NumericVector p_out(want_p ? N : 0), q_out(want_p ? N : 0);
  double nll = 0.0;
  for (int j = 0; j < G; ++j) {
    const int s0 = start[j], s1 = start[j + 1];
    const double gg = g[j];
    double num = 0.0, den = 0.0, capj = 0.0, llj = 0.0;
    for (int i = s0; i < s1; ++i) {
      const double q = plogis_(u[i] + gg);
      const double ai = a[i];
      const int cs = has_case ? caseR[i] : 0;
      double p = isR[i] ? (1.0 - ai) + ai * q : ai * q;
      capj += w[i] * ai * (q - (double) isR[i]);
      if (p < 1e-12) p = 1e-12;
      if (p > 1.0 - 1e-12) p = 1.0 - 1e-12;
      double li;
      if (isR[i] && cs > 0) {
        const double la = std::log(std::max(ai, 1e-300)), l1a = std::log(std::max(1.0 - ai, 1e-300));
        const double lq = std::log(std::max(q, 1e-300)),  l1q = std::log(std::max(1.0 - q, 1e-300));
        li = (cs == 1) ? -(la + l1q) : (cs == 2) ? -(la + lq) : -l1a;
      } else {
        li = -(D[i] * std::log(p) + (1.0 - D[i]) * std::log(1.0 - p));
      }
      llj += w[i] * li;
      if (want_p) { p_out[i] = p; q_out[i] = q; }
      if (want_grad) {
        double dq, da;
        if (isR[i] && cs > 0) {
          dq = (cs == 1) ? -w[i] * q : (cs == 2) ? w[i] * (1.0 - q) : 0.0;
          da = (cs == 3) ? -w[i] * ai : w[i] * (1.0 - ai);
        } else {
          const double dl = w[i] * (D[i] - p) / (p * (1.0 - p));
          dq = dl * ai * q * (1.0 - q);
          da = dl * (q - (double) isR[i]) * ai * (1.0 - ai);
        }
        num += dq;
        den += w[i] * ai * q * (1.0 - q);
        gu[i] = dq;   // temporary storage
        ga[i] = da;   // temporary storage
      }
    }
    ll_fq[j] = llj; cap[j] = capj; nll += llj;
    if (want_grad) {
      const double lam = (den > 1e-300) ? num / den : 0.0;
      for (int i = s0; i < s1; ++i) {
        const double q = plogis_(u[i] + gg), ai = a[i];
        gu[i] = gu[i] - lam * w[i] * ai * q * (1.0 - q);
        ga[i] = ga[i] - lam * w[i] * (q - (double) isR[i]) * ai * (1.0 - ai);
      }
    }
  }
  return List::create(_["nll"] = nll, _["ll_fq"] = ll_fq, _["cap"] = cap,
                      _["gu"] = gu, _["ga"] = ga, _["p"] = p_out, _["q"] = q_out);
}

// Group sum of x by 1-based integer id (n groups).
// [[Rcpp::export]]
NumericVector gsum(NumericVector x, IntegerVector id, int n) {
  NumericVector out(n);
  const R_xlen_t N = x.size();
  for (R_xlen_t i = 0; i < N; ++i) out[id[i] - 1] += x[i];
  return out;
}

static inline void topk_add(std::vector<std::pair<double, int> >& sc, int m, double* cnt) {
  const int n = (int) sc.size();
  if (n <= m) {
    for (int t = 0; t < n; ++t) cnt[sc[t].second] += 1.0;
    return;
  }
  std::nth_element(sc.begin(), sc.begin() + (m - 1), sc.end(),
                   [](const std::pair<double, int>& x, const std::pair<double, int>& y) {
                     return x.first > y.first; });
  for (int t = 0; t < m; ++t) cnt[sc[t].second] += 1.0;
}

// Exact top-K (rank) selection by simulation, baseline and shocked scenario with
// common random numbers. In each draw: incumbents wake with prob mu (a); sleeping
// incumbents stay; m = number woken = open slots; unheld stocks are screened with
// prob phi (a); the m highest v + logistic eps among woken incumbents and screened
// outsiders fill the slots. Scenario 1 replaces phi of row kstar[j] (0-based global
// row index, -1 = none) by a1[j]. Uses R's RNG (set.seed reproducible).
// [[Rcpp::export]]
List ec_topk_sim(IntegerVector start, IntegerVector isR, NumericVector a, NumericVector v,
                 IntegerVector kstar, NumericVector a1, int R) {
  RNGScope scope;
  const int G = start.size() - 1;
  const R_xlen_t N = a.size();
  NumericVector c0(N), c1(N);
  double* p0 = c0.begin(); double* p1 = c1.begin();
  std::vector<int> woke, cand; std::vector<char> f0, f1;
  std::vector<std::pair<double, int> > sc0, sc1;
  for (int j = 0; j < G; ++j) {
    const int s0 = start[j], s1 = start[j + 1];
    const int ks = kstar[j];
    const double ak = a1[j];
    for (int r = 0; r < R; ++r) {
      woke.clear(); cand.clear(); f0.clear(); f1.clear();
      for (int i = s0; i < s1; ++i) {
        const double U = unif_rand();
        if (isR[i]) {
          p0[i] += 1.0; p1[i] += 1.0;
          if (U < a[i]) woke.push_back(i);
        } else {
          const bool b0 = U < a[i];
          const bool b1 = (i == ks) ? (U < ak) : b0;
          if (b0 || b1) { cand.push_back(i); f0.push_back(b0); f1.push_back(b1); }
        }
      }
      const int m = (int) woke.size();
      if (m == 0) continue;
      sc0.clear(); sc1.clear();
      for (int t = 0; t < m; ++t) {
        const int i = woke[t];
        p0[i] -= 1.0; p1[i] -= 1.0;
        const double U = unif_rand();
        const double s = v[i] + std::log(U / (1.0 - U));
        sc0.push_back(std::make_pair(s, i)); sc1.push_back(std::make_pair(s, i));
      }
      for (size_t t = 0; t < cand.size(); ++t) {
        const int i = cand[t];
        const double U = unif_rand();
        const double s = v[i] + std::log(U / (1.0 - U));
        if (f0[t]) sc0.push_back(std::make_pair(s, i));
        if (f1[t]) sc1.push_back(std::make_pair(s, i));
      }
      topk_add(sc0, m, p0);
      topk_add(sc1, m, p1);
    }
  }
  for (R_xlen_t i = 0; i < N; ++i) { p0[i] /= R; p1[i] /= R; }
  return List::create(_["p0"] = c0, _["p1"] = c1);
}
