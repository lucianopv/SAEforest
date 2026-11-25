# Without `subdomain` every one-level run must be byte-identical to 1.0.1.9003 (56c082e): the reference was
# frozen there by fixtures/make_onelevel_identity_reference.R, before any two-level change.
test_that("one-level runs are byte-identical to 56c082e", {
  ref <- readRDS(testthat::test_path("fixtures", "onelevel_identity_ref.rds"))
  got <- onelevel_identity_runs()
  expect_identical(names(got), names(ref))
  for (nm in names(ref)) expect_identical(got[[nm]], ref[[nm]], label = nm)
})
