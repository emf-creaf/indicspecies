library(indicspecies)

data(wetland)
groups <- c(rep(1, 17), rep(2, 14), rep(3,10))

wetkm <- kmeans(wetland, centers=3)
groupskm <- wetkm$cluster

test_that("Can run indicators",{
  expect_s3_class(ind1 <- indicators(X=wetland, cluster=groups, group=2, 
                             max.order = 3, verbose=FALSE, 
                             At=0.5, Bt=0.2), "indicators")   
  expect_s3_class(ind2 <- indicators(X=wetland, cluster=groups, group=2, 
                             max.order = 3, verbose=FALSE, 
                             At=0.5, Bt=0.2, nboot.ci = 100), "indicators") 
  expect_no_error(print(ind1))
  expect_no_error(print(ind2))
  
  expect_s3_class(pruneindicators(ind1), "indicators")
  expect_s3_class(pruneindicators(ind2), "indicators")
})

test_that("Can predict from indicators with and without confidence intervals", {
  set.seed(1)
  ind_no_ci <- indicators(
    X = wetland, cluster = groups, group = 2,
    max.order = 1, verbose = FALSE, At = 0.5, Bt = 0.2
  )
  ind_ci <- indicators(
    X = wetland, cluster = groups, group = 2,
    max.order = 1, verbose = FALSE, At = 0.5, Bt = 0.2, nboot.ci = 100
  )

  p1 <- predict(ind_no_ci, wetland)
  expect_type(p1, "double")
  expect_length(p1, nrow(wetland))
  expect_equal(names(p1), rownames(wetland))

  p2 <- predict(ind_ci, wetland)
  expect_true(is.matrix(p2))
  expect_equal(dim(p2), c(nrow(wetland), 3))
  expect_equal(rownames(p2), rownames(wetland))
  expect_equal(colnames(p2), c("Prob.", "lowerCI", "upperCI"))
  expect_equal(predict(ind_ci), p2)

  # All-zero site returns zeroes; site with an indicator returns its A stats
  newdata <- wetland[1:2, rev(ind_ci$finalsplist), drop = FALSE]
  newdata[1, ] <- 0
  newdata[2, ] <- 0
  newdata[2, ind_ci$finalsplist[1]] <- 1
  p_sub <- predict(ind_ci, newdata)
  expect_equal(unname(p_sub[1, ]), c(0, 0, 0))
  expect_equal(p_sub[2, ], ind_ci$A[1, ], ignore_attr = TRUE)

  # Pruned indicators with CI also predict cleanly
  p_pruned <- predict(pruneindicators(ind_ci), wetland)
  expect_true(is.matrix(p_pruned))
  expect_equal(ncol(p_pruned), 3)

  # Missing indicator taxon columns must still error
  expect_error(
    predict(ind_ci, wetland[, setdiff(colnames(wetland), ind_ci$finalsplist[1]), drop = FALSE]),
    "Not all taxon names that form indicators could be found in compositional table."
  )
})
