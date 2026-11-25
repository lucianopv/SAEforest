# FROZEN baseline for the two-level work. Run ONCE at 56c082e (1.0.1.9003), BEFORE any R/ change:
#   Rscript tests/testthat/fixtures/make_onelevel_identity_reference.R
# test-onelevel-identity.R holds every later build, called WITHOUT `subdomain`, to these objects
# with expect_identical: the two-level path must leave the one-level path byte-identical.
pkgload::load_all(quiet = TRUE)
source(testthat::test_path("helper-fixtures.R"))
source(testthat::test_path("helper-onelevel-identity.R"))
ref <- onelevel_identity_runs()
saveRDS(ref, testthat::test_path("fixtures", "onelevel_identity_ref.rds"))
cat("saved", length(ref), "runs:", paste(names(ref), collapse = ", "), "\n")
