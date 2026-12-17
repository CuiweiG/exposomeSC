# tests/testthat/test-dose-response-covariates.R
# run_dose_response() and run_dose_response_gam() with covariates, against
# lm() and mgcv::gam() fits written here.

## Donors with twelve monocytes each and 30 genes. Age rises with the
## exposure E1, so that adjusting for it changes the slope; G1 depends on E1
## and age, G2 on E1 squared and age. The last donor has no age.
.make_dose_scee <- function(n_donors = 16L) {
    withr::local_seed(20261217)
    donors <- sprintf("D%02d", seq_len(n_donors))
    donor <- rep(donors, each = 12L)
    e1 <- stats::setNames(round(seq(-1.5, 1.5, length.out = n_donors) +
        stats::rnorm(n_donors, sd = 0.1), 3), donors)
    age <- stats::setNames(round(45 + 8 * e1 +
        stats::rnorm(n_donors, sd = 5)), donors)
    sex <- stats::setNames(rep_len(c(0, 1), n_donors), donors)
    counts <- matrix(stats::rpois(30L * length(donor), 20), nrow = 30L,
        dimnames = list(paste0("G", 1:30), paste0("c", seq_along(donor))))
    e <- e1[donor]
    a <- (age[donor] - 45) / 10
    counts[1L, ] <- stats::rpois(length(donor), 20 * exp(0.5 * e + 0.4 * a))
    counts[2L, ] <- stats::rpois(length(donor),
        20 * exp(0.6 * e^2 - 0.3 * a))
    sce <- SingleCellExperiment::SingleCellExperiment(
        assays = list(counts = counts),
        colData = S4Vectors::DataFrame(donor_id = donor, cell_type = "Mono"))
    exp_mat <- cbind(E1 = e1, age = age, sex = sex)
    exp_mat[n_donors, "age"] <- NA
    build_scee(sce, exp_mat, sample_col = "donor_id")
}

## log2(CPM + 1) of the donor sums, with the column sums as library sizes.
.reference_log_cpm <- function(scee, donors) {
    counts <- SummarizedExperiment::assay(scee, "counts")
    donor <- SummarizedExperiment::colData(scee)$donor_id
    pseudobulk <- t(rowsum(t(counts), donor))[, donors, drop = FALSE]
    log2(t(t(pseudobulk) / colSums(pseudobulk) * 1e6) + 1)
}

## The data of one gene's models: expression, exposure and covariates of the
## donors with no missing value.
.reference_dose_data <- function(scee, gene, covariates) {
    exp_mat <- exposureData(scee)
    donors <- rownames(exp_mat)[stats::complete.cases(
        exp_mat[, c("E1", covariates), drop = FALSE])]
    data <- data.frame(y = .reference_log_cpm(scee, donors)[gene, ],
        dose = exp_mat[donors, "E1"])
    for (covariate in covariates) data[[covariate]] <- exp_mat[donors,
        covariate]
    data
}

.dose_terms <- function(terms, covariates) {
    stats::reformulate(c(terms, covariates), response = "y")
}

## The error of both functions for an exposure that is constant, or nearly
## so, among the donors in the fit.
.not_identifiable <- paste("The exposure does not vary among the donors in",
    "the fit, or varies too little relative to its size to be told apart",
    "from a constant, so it is not identifiable.")

## lm() fits of the polynomials up to `degree`, each with the covariates.
.reference_polynomials <- function(data, covariates, degree) {
    terms <- list(linear = "dose", quadratic = c("dose", "I(dose^2)"),
        cubic = c("dose", "I(dose^2)", "I(dose^3)"))[seq_len(degree)]
    lapply(terms, function(term) lm(.dose_terms(term, covariates),
        data = data))
}

## One row of run_dose_response_gam() against mgcv::gam() fits with basis
## dimension k, and leave-one-out fits with the package's cap on k.
.expect_gam_matches <- function(row, data, k, covariates) {
    smooth_term <- function(k) sprintf("s(dose, k = %d, bs = 'tp')", k)
    linear <- lm(.dose_terms("dose", covariates), data = data)
    smooth <- mgcv::gam(.dose_terms(smooth_term(k), covariates), data = data,
        method = "REML")
    departure <- mgcv::gam(.dose_terms(c("dose", sprintf(
        "s(dose, k = %d, bs = 'tp', m = c(2, 0))", k)), covariates),
        data = data, method = "REML")
    n <- nrow(data)
    predicted_linear <- predicted_smooth <- numeric(n)
    for (i in seq_len(n)) {
        train <- data[-i, ]
        k_train <- min(k, n - 2L - length(covariates),
            length(unique(train$dose)))
        predicted_linear[i] <- predict(lm(.dose_terms("dose", covariates),
            data = train), newdata = data[i, ])
        predicted_smooth[i] <- predict(mgcv::gam(.dose_terms(
            smooth_term(k_train), covariates), data = train,
            method = "REML"), newdata = data[i, ])
    }
    total <- sum((data$y - mean(data$y))^2)
    smooth_table <- summary(smooth)$s.table
    expect_equal(row$edf, smooth_table[1L, "edf"], tolerance = 1e-6)
    expect_equal(row$p_smooth, smooth_table[1L, "p-value"], tolerance = 1e-6)
    expect_equal(row$p_nonlinear, summary(departure)$s.table[1L, "p-value"],
        tolerance = 1e-6)
    expect_equal(row$AIC_linear, AIC(linear), tolerance = 1e-8)
    expect_equal(row$AIC_gam, AIC(smooth), tolerance = 1e-6)
    expect_equal(row$R2_linear, summary(linear)$r.squared, tolerance = 1e-8)
    expect_equal(row$R2_gam, summary(smooth)$r.sq, tolerance = 1e-6)
    expect_equal(row$deviance_explained, summary(smooth)$dev.expl,
        tolerance = 1e-6)
    expect_equal(row$R2_loocv_linear,
        1 - sum((data$y - predicted_linear)^2) / total, tolerance = 1e-8)
    expect_equal(row$R2_loocv_gam,
        1 - sum((data$y - predicted_smooth)^2) / total, tolerance = 1e-6)
    expect_identical(row$n_donors, n)
}

test_that("run_dose_response fits the polynomials with the covariates", {
    scee <- .make_dose_scee()
    covariates <- c("age", "sex")
    expect_message(
        res <- as.data.frame(run_dose_response(scee, exposure = "E1",
            celltype = "Mono", target_genes = c("G1", "G2"),
            covariates = covariates)),
        paste("Leaving 1 donor(s) with a missing value of 'E1' or of a",
            "covariate ('age', 'sex') out of the fits."),
        fixed = TRUE)
    for (gene in c("G1", "G2")) {
        fits <- .reference_polynomials(
            .reference_dose_data(scee, gene, covariates), covariates, 3L)
        aics <- vapply(fits, AIC, numeric(1))
        row <- res[res$gene == gene, ]
        expect_equal(row$linear_coef, unname(coef(fits$linear)["dose"]),
            tolerance = 1e-8)
        expect_equal(row$AIC_linear, unname(aics["linear"]),
            tolerance = 1e-8)
        expect_equal(row$AIC_best, min(aics), tolerance = 1e-8)
        expect_identical(row$best_model, names(which.min(aics)))
        expect_identical(row$nonlinear_model, "cubic")
        expect_equal(row$p_nonlinear,
            anova(fits$linear, fits$cubic)[2L, "Pr(>F)"], tolerance = 1e-8)
        expect_identical(row$n_donors, 15L)
    }
    ## adjusting for age changes the slope of G1
    unadjusted <- as.data.frame(run_dose_response(scee, exposure = "E1",
        celltype = "Mono", target_genes = "G1"))
    expect_gt(abs(unadjusted$linear_coef - res$linear_coef[res$gene == "G1"]),
        0.05)
})

test_that("the cubic needs six donors more than covariates", {
    covariates <- c("age", "sex")
    ## 7 donors with an age: the quadratic is the nonlinear model
    scee <- .make_dose_scee(8L)
    res <- as.data.frame(suppressMessages(run_dose_response(scee,
        exposure = "E1", celltype = "Mono", target_genes = "G2",
        covariates = covariates)))
    fits <- .reference_polynomials(
        .reference_dose_data(scee, "G2", covariates), covariates, 2L)
    aics <- vapply(fits, AIC, numeric(1))
    expect_identical(res$nonlinear_model, "quadratic")
    expect_equal(res$p_nonlinear,
        anova(fits$linear, fits$quadratic)[2L, "Pr(>F)"], tolerance = 1e-8)
    expect_equal(res$AIC_best, min(aics), tolerance = 1e-8)
    expect_identical(res$best_model, names(which.min(aics)))
    expect_identical(res$n_donors, 7L)
    ## 6 donors with an age are too few for the cubic of max_degree = 3
    expect_error(suppressMessages(run_dose_response(.make_dose_scee(7L),
        exposure = "E1", celltype = "Mono", target_genes = "G2",
        covariates = covariates)),
        paste("Need >= 7 donors with a non-missing exposure and covariates",
            "for degree-3 polynomial with 2 covariate(s). Found: 6"),
        fixed = TRUE)
})

test_that("run_dose_response without covariates fits the exposure alone", {
    scee <- .make_dose_scee()
    res <- as.data.frame(run_dose_response(scee, exposure = "E1",
        celltype = "Mono", target_genes = "G2"))
    fits <- .reference_polynomials(
        .reference_dose_data(scee, "G2", character()), character(), 3L)
    expect_identical(res$n_donors, 16L)
    expect_equal(res$linear_coef, unname(coef(fits$linear)["dose"]),
        tolerance = 1e-8)
    expect_equal(res$p_nonlinear,
        anova(fits$linear, fits$cubic)[2L, "Pr(>F)"], tolerance = 1e-8)
    expect_identical(
        run_dose_response(scee, exposure = "E1", celltype = "Mono",
            target_genes = "G2", covariates = NULL),
        run_dose_response(scee, exposure = "E1", celltype = "Mono",
            target_genes = "G2"))
})

.expect_covariate_checks <- function(fit, scee) {
    expect_error(fit(scee, exposure = "E1", celltype = "Mono",
        covariates = "nope"),
        "Covariate(s) not found in exposureData: nope", fixed = TRUE)
    expect_error(fit(scee, exposure = "E1", celltype = "Mono",
        covariates = "E1"),
        "The exposure must not also be listed as a covariate.",
        fixed = TRUE)
    expect_error(fit(scee, exposure = "E1", celltype = "Mono",
        covariates = c("age", "age")),
        "Each covariate must be listed once.", fixed = TRUE)
}

test_that("covariates of run_dose_response() are checked", {
    .expect_covariate_checks(run_dose_response, .make_dose_scee())
})

test_that("covariates of run_dose_response_gam() are checked", {
    skip_if_not_installed("mgcv")
    .expect_covariate_checks(run_dose_response_gam, .make_dose_scee())
})

test_that("a covariate collinear with the exposure is dropped and named", {
    skip_if_not_installed("mgcv")
    scee <- .make_dose_scee()
    exposures <- exposureData(scee)
    exposureData(scee) <- cbind(exposures, twice = 2 * exposures[, "E1"],
        flat = 1)
    dropped <- paste("Mono: covariate column(s) twice dropped from the",
        "design as collinear with the other terms; the test is not adjusted",
        "for them.")
    fits <- list(
        run_dose_response = function(...) run_dose_response(...),
        run_dose_response_gam = function(...) run_dose_response_gam(...,
            loocv = FALSE))
    for (name in names(fits)) {
        expect_warning(
            collinear <- suppressMessages(fits[[name]](scee,
                exposure = "E1", celltype = "Mono",
                target_genes = c("G1", "G2"),
                covariates = c("age", "twice"))),
            dropped, fixed = TRUE)
        ## the fits are those of the design that was kept; with 15 donors
        ## both calls give the smooth the same k, min(15 - 1 - 2, 10, 15)
        adjusted <- suppressMessages(fits[[name]](scee, exposure = "E1",
            celltype = "Mono", target_genes = c("G1", "G2"),
            covariates = "age"))
        expect_identical(as.data.frame(collinear), as.data.frame(adjusted),
            info = name)
    }
    ## an exposure that does not vary is refused, whatever the covariates;
    ## run_dose_response_gam() refuses a constant exposure before this, for
    ## having fewer than four distinct values
    expect_error(suppressMessages(run_dose_response(scee, exposure = "flat",
        celltype = "Mono", target_genes = "G1", covariates = "age")),
        .not_identifiable, fixed = TRUE)
})

test_that("run_dose_response refuses a nearly constant exposure", {
    scee <- .make_dose_scee()
    exposures <- exposureData(scee)
    ## values 1e-10 apart around 1 vary too little relative to their size
    exposureData(scee) <- cbind(exposures, flat = 1,
        nearly_flat = 1 + 1e-10 * seq_len(nrow(exposures)))
    for (exposure in c("flat", "nearly_flat")) {
        expect_error(run_dose_response(scee, exposure = exposure,
            celltype = "Mono", target_genes = "G1"),
            .not_identifiable, fixed = TRUE, info = exposure)
    }
})

test_that("run_dose_response fits an exposure shifted by a large constant", {
    scee <- .make_dose_scee()
    exposures <- exposureData(scee)
    ## E1 plus 1e4 varies enough for the rank check; lm() dropped raw powers
    ## of it as collinear, so that p_nonlinear was missing
    exposureData(scee) <- cbind(exposures, shifted = exposures[, "E1"] + 1e4)
    labels <- c("gene", "best_model", "nonlinear_model")
    for (covariates in list(NULL, "age")) {
        fit <- function(exposure) {
            as.data.frame(suppressMessages(run_dose_response(scee,
                exposure = exposure, celltype = "Mono",
                target_genes = c("G1", "G2"), covariates = covariates)))
        }
        shifted <- fit("shifted")
        original <- fit("E1")
        expect_identical(shifted[, labels], original[, labels])
        ## each value to a relative tolerance of 1e-6
        for (column in c("linear_coef", "AIC_linear", "AIC_best",
                         "p_nonlinear")) {
            for (i in seq_len(nrow(original))) {
                expect_equal(shifted[[column]][i], original[[column]][i],
                    tolerance = 1e-6, info = paste(column,
                        original$gene[i], toString(covariates)))
            }
        }
    }
})

test_that("run_dose_response_gam refuses a nearly constant exposure", {
    skip_if_not_installed("mgcv")
    scee <- .make_dose_scee()
    exposures <- exposureData(scee)
    ## 16 values 1e-10 apart pass the check for four distinct values, so the
    ## call reaches the rank check; an exactly constant exposure stops
    ## before it
    exposureData(scee) <- cbind(exposures,
        nearly_flat = 1 + 1e-10 * seq_len(nrow(exposures)))
    expect_error(run_dose_response_gam(scee, exposure = "nearly_flat",
        celltype = "Mono", target_genes = "G1", loocv = FALSE),
        .not_identifiable, fixed = TRUE)
})

test_that("run_dose_response_gam fits the smooth with the covariates", {
    skip_if_not_installed("mgcv")
    scee <- .make_dose_scee()
    covariates <- c("age", "sex")
    res <- as.data.frame(suppressMessages(run_dose_response_gam(scee,
        exposure = "E1", celltype = "Mono", target_genes = c("G1", "G2"),
        covariates = covariates)))
    ## 15 donors: k = min(15 - 1 - 2, 10, 15 distinct values)
    for (gene in c("G1", "G2")) {
        .expect_gam_matches(res[res$gene == gene, ],
            .reference_dose_data(scee, gene, covariates), 10L, covariates)
    }
})

test_that("run_dose_response_gam lowers the default k by the covariates", {
    skip_if_not_installed("mgcv")
    scee <- .make_dose_scee(10L)
    covariates <- c("age", "sex")
    res <- as.data.frame(suppressMessages(run_dose_response_gam(scee,
        exposure = "E1", celltype = "Mono", target_genes = "G2",
        covariates = covariates)))
    ## 9 donors: k = min(9 - 1 - 2, 10, 9 distinct values)
    .expect_gam_matches(res, .reference_dose_data(scee, "G2", covariates),
        6L, covariates)
})

test_that("run_dose_response_gam checks donors and k against covariates", {
    skip_if_not_installed("mgcv")
    scee <- .make_dose_scee()
    expect_error(suppressMessages(run_dose_response_gam(scee,
        exposure = "E1", celltype = "Mono", target_genes = "G1", k = 13L,
        covariates = c("age", "sex"), loocv = FALSE)),
        paste("k (13) exceeds the number of donors less one, less the",
            "number of covariates (12)."),
        fixed = TRUE)
    ## 7 donors with an age are too few for a smooth and 2 covariates
    expect_error(suppressMessages(run_dose_response_gam(.make_dose_scee(8L),
        exposure = "E1", celltype = "Mono", target_genes = "G1",
        covariates = c("age", "sex"), loocv = FALSE)),
        paste("Need >= 8 donors with a non-missing exposure and covariates",
            "for GAM. Found: 7"),
        fixed = TRUE)
    ## without covariates the cap is the number of distinct values
    res <- run_dose_response_gam(scee, exposure = "E1", celltype = "Mono",
        target_genes = "G1", k = 13L, loocv = FALSE)
    expect_identical(res$n_donors, 16L)
})
