
test_that("PSOCK uses the loaded package even when its library is not in .libPaths", {
  current <- normalizePath(getNamespaceInfo(asNamespace("DANDELIONdev2"),"path"),winslash="/")
  loaded_lib <- dirname(current)
  old <- .libPaths()
  if (identical(loaded_lib,normalizePath(R.home("library"),winslash="/"))) {
    skip("Requires a package installed outside the system library.")
  }
  on.exit(.libPaths(old),add=TRUE)
  .libPaths(old[normalizePath(old,winslash="/") != loaded_lib])
  paths <- DANDELIONdev2:::.run_apply(1:2,function(i)
    normalizePath(getNamespaceInfo(asNamespace("DANDELIONdev2"),"path"),winslash="/"),
    n_cores=2,parallel_backend="psock",show_progress=FALSE,verbose=FALSE)
  expect_identical(unlist(paths,use.names=FALSE),rep(current,2))
})