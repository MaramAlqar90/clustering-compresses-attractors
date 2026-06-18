#include <Rcpp.h>
#include <algorithm>
#include <cstdint>
#include <string>
#include <unordered_map>
#include <vector>

using namespace Rcpp;

namespace {

std::string pack_state(const IntegerVector& state) {
  const int n = state.size();
  const int nbytes = (n + 7) / 8;
  std::string key(static_cast<std::size_t>(nbytes), '\0');

  for (int i = 0; i < n; ++i) {
    if (state[i] != 0) {
      const int byte_index = i / 8;
      const int bit_index = i % 8;
      key[static_cast<std::size_t>(byte_index)] =
        static_cast<char>(
          static_cast<unsigned char>(key[static_cast<std::size_t>(byte_index)]) |
          static_cast<unsigned char>(1u << bit_index)
        );
    }
  }

  return key;
}

}  // namespace

// Exact synchronous attractor detection for a signed-threshold Boolean network.
//
// A(i, j) is the signed weight from node i to node j.
// The update rule is:
//   state_j(t + 1) = 1 if sum_i A(i, j) * state_i(t) > threshold_j,
//                    0 otherwise.
//
// The state space is finite and deterministic for each run. The first repeated
// state identifies the exact attractor period. Packed binary states are used as
// hash-table keys to reduce memory use.
//
// [[Rcpp::export]]
List detect_attractor_rcpp(
    const IntegerMatrix& A,
    const IntegerVector& initial_state,
    const NumericVector& thresholds,
    const int max_iters = 1000000) {

  if (A.nrow() != A.ncol()) {
    stop("A must be a square matrix.");
  }

  const int n = A.ncol();

  if (initial_state.size() != n) {
    stop("initial_state length must equal the number of nodes.");
  }
  if (thresholds.size() != n) {
    stop("thresholds length must equal the number of nodes.");
  }
  if (max_iters < 2) {
    stop("max_iters must be at least 2.");
  }

  std::unordered_map<std::string, int> first_seen;
  first_seen.reserve(static_cast<std::size_t>(
    std::min(max_iters, 1000000)
  ));

  std::vector<std::string> history;
  history.reserve(static_cast<std::size_t>(
    std::min(max_iters, 1000000)
  ));

  IntegerVector current_state = clone(initial_state);
  IntegerVector next_state(n);

  std::string current_key = pack_state(current_state);
  first_seen.emplace(current_key, 0);
  history.push_back(current_key);

  for (int t = 1; t < max_iters; ++t) {
    for (int j = 0; j < n; ++j) {
      double input_sum = 0.0;
      for (int i = 0; i < n; ++i) {
        input_sum += static_cast<double>(A(i, j)) *
                     static_cast<double>(current_state[i]);
      }
      next_state[j] = (input_sum > thresholds[j]) ? 1 : 0;
    }

    const std::string next_key = pack_state(next_state);
    const auto hit = first_seen.find(next_key);

    if (hit != first_seen.end()) {
      int t1 = hit->second;
      int t2 = t;
      const int period = t2 - t1;

      // Backtrack over already stored states where possible. This does not
      // change the exact period, but reports the earliest aligned repeat.
      int backtrack = 0;
      const int max_backtrack = std::min(period, t1);
      for (int bt = 1; bt < max_backtrack; ++bt) {
        if (history[static_cast<std::size_t>(t1 - bt)] ==
            history[static_cast<std::size_t>(t2 - bt)]) {
          backtrack = bt;
        } else {
          break;
        }
      }

      t1 -= backtrack;
      t2 -= backtrack;

      return List::create(
        Named("found") = true,
        Named("timed_out") = false,
        Named("iteration_1") = t1,
        Named("iteration_2") = t2,
        Named("attractor_period") = t2 - t1,
        Named("iterations_examined") = t
      );
    }

    first_seen.emplace(next_key, t);
    history.push_back(next_key);
    current_state = clone(next_state);
  }

  return List::create(
    Named("found") = false,
    Named("timed_out") = true,
    Named("iteration_1") = NA_INTEGER,
    Named("iteration_2") = NA_INTEGER,
    Named("attractor_period") = NA_INTEGER,
    Named("iterations_examined") = max_iters
  );
}
