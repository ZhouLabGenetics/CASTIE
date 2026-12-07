# The historical CLI/API default c(0, 0) requests automatic starting values;
# expand it to the *model's* number of components before indexing free terms.
.step1_tau_init <- function(x, k) {
  if (is.numeric(x) && length(x) && all(is.finite(x))) {
    if (length(x) == 2L && all(x == 0)) {
      return(numeric(k))
    }
    if (length(x) == k) {
      return(as.numeric(x))
    }
    # The existing CLI retry supplies c(1, 0.1, 0) even to two-term fits.
    if (length(x) > k && all(x[(k + 1L):length(x)] == 0)) {
      return(as.numeric(x[seq_len(k)]))
    }
  }
  stop(errorCondition(
    paste0(
      "tauInit requires ", k,
      " finite model-specific values, or 0,0 for automatic initialization"
    ),
    class = "castie_invalid_tau_init"
  ))
}
