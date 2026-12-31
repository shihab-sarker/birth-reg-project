# 06_assumption_checks.R
# Checks of the assumptions of every method (section "Sensitivity analyses" of the paper).
# In all tests a large p value means that the assumption holds. "Largest change" is the
# largest change of any adjusted odds ratio when the model is fitted without the assumption.
# Needs data/processed/children.rds from 01_data.R.

source(here::here("analysis", "00_setup.R"))
library(future.apply)
plan(multisession, workers = n_cores)

children <- readRDS(children_file)
both     <- bind_rows(children)
designs  <- lapply(children, function(d) subset(survey_design(d), in_main))
pooled   <- subset(survey_design(both), in_main)
logistic <- lapply(designs, fit_logistic, vars = model_vars)
data     <- lapply(children, function(d) {
  # A few clusters have two district codes: the code of most of their children is used
  d$district <- ave(d$district, d$cluster, FUN = function(x) {
    as.numeric(names(which.max(table(x))))
  })
  filter(d, in_main)
})

checks <- data.frame()
add <- function(method, check, bangladesh = "", nepal = "", both = "") {
  checks <<- bind_rows(checks, data.frame(method, check, Bangladesh = bangladesh, Nepal = nepal,
                                          "Both countries" = both, check.names = FALSE))
}
# The same check for each country; f(country) returns a text
add_by_country <- function(method, check, f) add(method, check, f("Bangladesh"), f("Nepal"))
p_text <- function(p) ifelse(p < 0.001, "p < 0.001", paste("p =", num(p, 3)))

largest_change <- function(new, old, terms = setdiff(names(old), "(Intercept)")) {
  change <- 100 * (exp(abs(new[terms] - old[terms])) - 1)
  k <- which.max(change)
  sprintf("largest change %s%% (%s: %s to %s)", num(change[k], 1), terms[k],
          num(exp(old[terms[k]]), 2), num(exp(new[terms[k]]), 2))
}

# ---- 1. Survey estimates ------------------------------------------------------------------

add_by_country("Survey estimates", "Fewest clusters in a stratum (at least 2)", function(country) {
  num(min(tapply(children[[country]]$psu, children[[country]]$stratum, n_distinct)), 0)
})
add_by_country("Survey estimates", "Smallest expected count in the chi-square tests", function(country) {
  d <- filter(children[[country]], in_full)                    # the children of Table 1
  num(min(sapply(model_vars, function(v) {
    x <- table(d[[v]], d$registered)
    min(outer(rowSums(x), colSums(x)) / sum(x))
  })), 1)
})

# ---- 2. Logistic models ---------------------------------------------------------------------

add_by_country("Logistic model", "Children not registered for each parameter", function(country) {
  num(sum(data[[country]]$registered == 0) / length(coef(logistic[[country]])), 1)
})

# Collinearity: generalised variance inflation factor (Fox and Monette 1992), from the
# usual (not the survey) covariance matrix
add_by_country("Logistic model", "Largest generalised variance inflation factor", function(country) {
  m <- glm(reformulate(model_vars, "registered"), family = quasibinomial(), weights = weight,
           data = data[[country]])
  R <- cov2cor(vcov(m)[-1, -1])
  term <- attr(model.matrix(m), "assign")[-1]
  num(max(sapply(unique(term), function(k) {
    i <- term == k
    det(R[i, i, drop = FALSE]) * det(R[!i, !i]) / det(R)
  })), 2)
})

# Link test: the squared linear predictor should add nothing to the model.
# Goodness of fit (Archer and Lemeshow 2006): the mean residuals of ten groups of children,
# ordered by predicted probability, should all be zero
fit_tests <- function(model, design) {
  eta <- as.numeric(predict(model, type = "link"))
  p <- plogis(eta)
  w <- weights(design)
  o <- order(p)
  tenth <- integer(length(p))
  tenth[o] <- pmin(10, floor(10 * (cumsum(w[o]) - w[o] / 2) / sum(w)) + 1)
  design <- update(design, eta = eta, eta2 = eta^2, residual = registered - p, tenth = tenth)
  link <- coef(summary(fit_logistic(design, c("eta", "eta2"))))["eta2", 4]
  m <- svyby(~residual, ~tenth, design, svymean, covmat = TRUE)
  f <- degf(design)
  F_test <- (f - 8) / (f * 10) * drop(coef(m) %*% solve(vcov(m), coef(m)))
  paste0("link test ", p_text(link), "; goodness of fit ",
         p_text(pf(F_test, 9, f - 8, lower.tail = FALSE)))
}
add_by_country("Logistic model", "Form and fit of the model", function(country) {
  fit_tests(logistic[[country]], designs[[country]])
})

# Are the groups fine enough? The numeric variable is added to its groups
numeric <- c(age_group = "age_months", mother_age = "mother_age_years", hh_size = "hh_members",
             wealth = "wealth_score")
for (v in names(numeric)) {
  add_by_country("Logistic model", paste("Numeric variable added to the groups:", var_labels[[v]]),
    function(country) {
      m <- fit_logistic(designs[[country]], c(model_vars, numeric[[v]]))
      old <- coef(logistic[[country]])
      others <- names(old)[-1][!startsWith(names(old)[-1], v)]
      paste0(p_text(coef(summary(m))[numeric[[v]], 4]), "; ",
             largest_change(coef(m), old, others))
    })
}

# Does a single cluster decide the results? The model is fitted without each of the ten
# clusters with the largest influence
add_by_country("Logistic model", "Without one of the ten most influential clusters", function(country) {
  m <- logistic[[country]]
  d <- data[[country]]
  b <- coef(m)
  X <- model.matrix(reformulate(model_vars), d)
  p <- plogis(drop(X %*% b))
  score <- rowsum(X * d$weight * (d$registered - p), d$cluster)
  shift <- score %*% solve(crossprod(X * sqrt(d$weight * p * (1 - p)))) %*% diag(1 / SE(m))
  top <- order(-apply(abs(shift), 1, max))[1:10]
  new <- lapply(rownames(score)[top], function(cluster) {
    k <- d$cluster != as.numeric(cluster)
    coef(glm.fit(X[k, ], d$registered[k], d$weight[k], start = b, family = quasibinomial()))
  })
  largest_change(new[[which.max(sapply(new, function(n) max(abs(n - b)[-1])))]], b)
})

# Karnali: high odds ratio in Nepal, but few children who are not registered
karnali <- filter(data$Nepal, region == "Karnali")
add("Logistic model", "Karnali: children not registered, and their clusters",
    nepal = paste(sum(karnali$registered == 0), "children in",
                  n_distinct(karnali$cluster[karnali$registered == 0]), "of",
                  n_distinct(karnali$cluster), "clusters"))

# ---- 3. Multilevel models -----------------------------------------------------------------------

# Cluster means of the child, mother and household variables, as new columns
level1 <- names(child_household_vars)
means  <- lapply(data, function(d) {
  X <- model.matrix(reformulate(level1), d)[, -1]
  out <- as.data.frame(apply(X, 2, function(x) ave(x, d$cluster)))
  list(columns = setNames(out, paste0("mean_", seq_along(out))), terms = colnames(X))
})
# One child for each household, ten random draws
one_child <- lapply(data, function(d) {
  set.seed(seed)
  lapply(1:10, function(i) {
    d <- d[sample.int(nrow(d)), ]
    d[!duplicated(paste(d$cluster, d$household)), ]
  })
})

two_levels   <- "(1 | cluster)"
three_levels <- c("(1 | cluster)", "(1 | district)")
jobs <- list()
for (country in names(data)) {
  d <- cbind(data[[country]], means[[country]]$columns)
  d$is_urban <- as.numeric(d$area == "Urban")
  d$is_rural <- 1 - d$is_urban
  m <- names(means[[country]]$columns)
  new <- list(
    main           = list(d, model_vars, two_levels, TRUE),
    districts      = list(d, model_vars, three_levels, TRUE),
    null_districts = list(d, "1", three_levels, TRUE),
    means          = list(d, c(model_vars, m), two_levels, TRUE),
    means_district = list(d, c(model_vars, m), three_levels, TRUE),
    # Likelihood ratio tests and simulations need models without weights
    plain          = list(d, model_vars, two_levels, FALSE),
    plain_district = list(d, model_vars, three_levels, FALSE),
    two_variances  = list(d, model_vars, c("(0 + is_urban | cluster)", "(0 + is_rural | cluster)"),
                          FALSE))
  for (i in 1:10) new[[paste0("one_child", i)]] <-
    list(one_child[[country]][[i]], model_vars, two_levels, TRUE)
  names(new) <- paste(country, names(new))
  jobs <- c(jobs, new)
}
fits <- future_lapply(jobs, function(j) {
  m <- fit_multilevel(j[[1]], j[[2]], weighted = j[[4]], levels_above = j[[3]])
  stopifnot(m$fit$convergence == 0)
  list(b = fixef(m)$cond, V = vcov(m)$cond, loglik = as.numeric(logLik(m)),
       variance = sapply(VarCorr(m)$cond, function(v) v[1]))
}, future.seed = TRUE, future.packages = "glmmTMB")
plan(sequential)

ratio_test <- function(big, small) 2 * (big$loglik - small$loglik)
wald_test  <- function(fit, terms) {
  x <- drop(fit$b[terms] %*% solve(fit$V[terms, terms], fit$b[terms]))
  pchisq(x, length(terms), lower.tail = FALSE)
}

add_by_country("Multilevel model", "Districts as a third level", function(country) {
  f <- function(name) fits[[paste(country, name)]]
  x <- ratio_test(f("plain_district"), f("plain"))
  # The variance cannot be below 0, so the p value is half of the chi-square p value
  paste0("likelihood ratio ", num(x, 1), ", ", p_text(pchisq(x, 1, lower.tail = FALSE) / 2), "; ",
         largest_change(f("districts")$b, f("main")$b))
})
add_by_country("Multilevel model", "AOR of rural residence with districts", function(country) {
  f  <- fits[[paste(country, "districts")]]
  b  <- f$b[["areaRural"]]
  se <- sqrt(f$V["areaRural", "areaRural"])
  fmt_ci(exp(b), exp(b - qnorm(0.975) * se), exp(b + qnorm(0.975) * se))
})
add_by_country("Multilevel model", "Part of the community variation that lies between districts, %",
  function(country) {
    v <- fits[[paste(country, "null_districts")]]$variance
    num(100 * v[["district"]] / sum(v), 1)
  })
add_by_country("Multilevel model", "Cluster means of the variables added (Mundlak 1978)",
  function(country) {
    m <- names(means[[country]]$columns)
    paste0(p_text(wald_test(fits[[paste(country, "means")]], m)), "; with districts ",
           p_text(wald_test(fits[[paste(country, "means_district")]], m)))
  })
add_by_country("Multilevel model", "Different variance in urban and rural clusters", function(country) {
  f <- function(name) fits[[paste(country, name)]]
  p <- pchisq(ratio_test(f("two_variances"), f("plain")), 1, lower.tail = FALSE)
  paste0(p_text(p), "; ", largest_change(f("two_variances")$b, f("plain")$b))
})
add_by_country("Multilevel model", "One child for each household (median of ten draws)",
  function(country) {
    b <- sapply(1:10, function(i) fits[[paste0(country, " one_child", i)]]$b)
    largest_change(apply(b, 1, median), fits[[paste(country, "main")]]$b)
  })

# Are the random intercepts normal? The number of registered children of every cluster is
# compared with 1,000 data sets that are simulated from the model, where they are normal
add_by_country("Multilevel model", "Normal random intercepts (1,000 simulated data sets)",
  function(country) {
    d   <- data[[country]]
    f   <- fits[[paste(country, "plain")]]
    cl  <- as.integer(factor(d$cluster))
    eta <- drop(model.matrix(reformulate(model_vars), d)[, names(f$b)] %*% f$b)
    sd  <- sqrt(f$variance[["cluster"]])
    # Mean and variance of the number of registered children in each cluster
    u <- qnorm((1:400 - 0.5) / 400)
    P <- plogis(outer(eta, sd * u, "+"))
    M <- rowsum(P, cl)
    expected <- rowMeans(M)
    variance <- rowMeans(rowsum(P * (1 - P), cl)) + rowMeans(M^2) - expected^2
    z <- function(y) sort((drop(rowsum(y, cl)) - expected) / sqrt(variance))
    set.seed(seed, kind = "L'Ecuyer-CMRG")
    simulated <- replicate(1000, z(rbinom(length(eta), 1,
                                          plogis(eta + sd * rnorm(max(cl))[cl]))))
    middle <- rowMeans(simulated)
    spread <- apply(simulated, 1, stats::sd)
    deviation <- function(x) max(abs(x - middle) / spread)
    p_text(mean(apply(simulated, 2, deviation) >= deviation(z(d$registered))))
  })

# ---- 4. Decomposition and complete cases ----------------------------------------------------------

add("Decomposition", "Form and fit of the logistic model",
    fit_tests(fit_logistic(designs$Bangladesh, common_vars), designs$Bangladesh),
    fit_tests(fit_logistic(designs$Nepal, common_vars), designs$Nepal),
    fit_tests(fit_logistic(pooled, c(common_vars, "country")), pooled))

# Overlap: can the children of the two countries be compared? A model predicts the country
pooled <- update(pooled, nepal = as.numeric(country == "Nepal"))
score  <- as.numeric(predict(fit_logistic(pooled, common_vars, "nepal"), type = "link"))
nepal  <- pooled$variables$nepal == 1
inside <- function(x, other) paste0(num(100 * mean(x >= min(other) & x <= max(other)), 1), "%")
add("Decomposition", "Children inside the range of the other country",
    inside(score[!nepal], score[nepal]), inside(score[nepal], score[!nepal]))

# Children who were left out because of missing data: do they differ in registration, and
# do the results change when the others are weighted for the chance of being kept?
add_by_country("Complete cases", "Children left out because of missing data", function(country) {
  d <- mutate(children[[country]], kept = as.numeric(in_main))
  design <- survey_design(d)
  test  <- coef(summary(fit_logistic(design, "kept")))[2, 4]
  known <- model_vars[!sapply(d[model_vars], anyNA)]
  chance <- predict(fit_logistic(design, known, "kept"), type = "response")
  d$weight <- d$weight / as.numeric(chance)
  m <- fit_logistic(subset(survey_design(d), in_main), model_vars)
  paste0(p_text(test), "; ", largest_change(coef(m), coef(logistic[[country]])))
})

# The results are long texts, so the terminal shows them as a list
cat("\nChecks of the assumptions (a large p value: the assumption holds)\n")
for (i in seq_len(nrow(checks))) {
  result <- unlist(checks[i, -(1:2)])
  result <- result[result != ""]
  cat("\n", checks$method[i], ": ", checks$check[i], "\n",
      paste0("  ", names(result), ": ", result, "\n"), sep = "")
}
save_table(checks, "assumption_checks")
