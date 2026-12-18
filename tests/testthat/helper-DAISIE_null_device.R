# Plots in the tests go to a graphics device that writes no file; the device
# is closed when the calling test (or function) ends
local_null_device <- function(env = parent.frame()) {
  grDevices::pdf(NULL)
  device <- grDevices::dev.cur()
  withr::defer(grDevices::dev.off(device), envir = env)
  invisible(device)
}
