# The log density of the base-R forward pass of DAISIE_A_NN against PyTorch, on the 20 test archipelagos of every member.
# PyTorch computes in single precision: differences of 1e-6 to 1e-4 are normal; the script stops (exit code 1) above 1e-3.
#   Rscript check_r_vs_torch.R <model folder (member0, member1, ...)>
suppressMessages(library(DAISIE))
for (d in commandArgs(TRUE)) {
  mx <- 0
  for (k in list.files(d, "^member[0-9]+$", full.names = TRUE)) {
    m <- DAISIE:::DAISIE_A_nn_read_member(k)
    X <- as.matrix(utils::read.table(file.path(k, "test_x.txt"))); Z <- as.matrix(utils::read.table(file.path(k, "test_z.txt")))
    lt <- scan(file.path(k, "test_logp_torch.txt"), quiet = TRUE)
    mx <- max(mx, max(abs(DAISIE:::DAISIE_A_nn_logp(m, X, Z) - lt)))
  }
  cat(sprintf("%-28s largest difference of the log density, R against PyTorch: %.2e\n", d, mx))
  if (mx > 1e-3) { cat("ERROR: R and PyTorch differ by more than 1e-3\n"); quit(status = 1) }
}
