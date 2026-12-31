# 00_setup.R
# Reads the settings and defines the names of the variables and the short functions that
# several scripts use. Every script reads this file first. here() finds the project folder
# (the folder with the file .here), so all paths are right on every computer.

library(dplyr)      # data handling
library(survey)     # survey-weighted estimates and models
library(glmmTMB)    # multilevel models

# ---- Settings (config/config.yml) ----------------------------------------------------

config   <- yaml::read_yaml(here::here("config", "config.yml"))
folders  <- lapply(config$folders, here::here)      # full paths
seed     <- config$analysis$seed
n_reps   <- config$analysis$repetitions
n_boot   <- config$analysis$bootstrap
n_orders <- config$analysis$bootstrap_orders
n_cores  <- config$analysis$cores

for (folder in folders[c("processed", "tables", "figures")]) {
  dir.create(folder, showWarnings = FALSE, recursive = TRUE)
}
children_file <- file.path(folders$processed, "children.rds")      # made by 01_data.R
models_file   <- file.path(folders$processed, "main_models.rds")   # made by 03_models.R

options(survey.lonely.psu = "adjust")     # strata with a single cluster

# ---- Variables of the models ------------------------------------------------------

child_household_vars <- c(
  age_group     = "Child age (months)",
  sex           = "Sex of child",
  birth_order   = "Birth order",
  mother_educ   = "Mother's education",
  mother_age    = "Mother's age (years)",
  internet_use  = "Internet use by the mother",
  head_sex      = "Sex of household head",
  hh_size       = "Household size",
  religion      = "Religion of household head",
  wealth        = "Wealth quintile")
community_vars <- c(
  area          = "Place of residence",
  region        = "Region",
  comm_educ     = "Community maternal education",
  comm_poverty  = "Community poverty")
var_labels <- c(child_household_vars, community_vars)

model_vars  <- names(var_labels)                              # models of one country
common_vars <- setdiff(model_vars, c("religion", "region"))   # both countries together

# ---- Survey estimates ---------------------------------------------------------------

# Survey design: children in clusters (PSU) in strata, with the child weight.
# It is always built with all completed interviews; subsets are taken afterwards,
# so that the standard errors stay correct.
survey_design <- function(data) {
  svydesign(ids = ~psu, strata = ~stratum, weights = ~weight, data = data, nest = TRUE)
}

# Weighted percentage of a 0/1 variable with its 95% CI (logit scale)
percent_ci <- function(design, outcome = "registered") {
  design <- design[!is.na(design$variables[[outcome]]), ]
  est <- svyciprop(reformulate(outcome), design, method = "xlogit")
  ci  <- attr(est, "ci")
  data.frame(n = nrow(design), pct = 100 * as.numeric(est),
             low = 100 * ci[[1]], high = 100 * ci[[2]])
}

# The same for every category of a grouping variable, with the weighted share of
# children in each category and the p value of the Rao-Scott chi-square test
percent_by <- function(design, group, outcome = "registered") {
  design <- design[!is.na(design$variables[[group]]), ]
  design$variables[[group]] <- droplevels(design$variables[[group]])
  x <- design$variables[[group]]
  rows <- lapply(levels(x), function(l) percent_ci(design[x == l, ], outcome))
  share <- 100 * prop.table(svytable(reformulate(group), design))
  test  <- svychisq(reformulate(c(group, outcome)), design, statistic = "F")
  data.frame(variable = group, category = levels(x), bind_rows(rows),
             share = as.numeric(share), p = as.numeric(test$p.value))
}

# Difference in coverage between two groups, in percentage points, with 95% CI.
# `group` is a TRUE/FALSE column: TRUE minus FALSE
difference_ci <- function(design, group, outcome = "registered") {
  m  <- svyglm(reformulate(group, outcome), design)
  b  <- coef(summary(m))
  t  <- qt(0.975, m$df.residual)
  data.frame(first = 100 * sum(b[, 1]), second = 100 * b[1, 1], diff = 100 * b[2, 1],
             low = 100 * (b[2, 1] - t * b[2, 2]), high = 100 * (b[2, 1] + t * b[2, 2]))
}

# ---- Regression models ----------------------------------------------------------------

# Survey-weighted logistic model
fit_logistic <- function(design, vars, outcome = "registered") {
  svyglm(reformulate(vars, outcome), design, family = quasibinomial())
}

# Two-level logistic model: children in clusters, with a random intercept.
# The child weights are scaled so that they add up to the number of children in
# each cluster (Carle 2009, method A). `levels_above` can add a third level.
fit_multilevel <- function(data, vars = "1", outcome = "registered", weighted = TRUE,
                           levels_above = "(1 | cluster)") {
  data$w <- if (weighted) data$weight / ave(data$weight, data$cluster) else 1
  # The only warning that is expected: weights that are not whole numbers
  withCallingHandlers(
    glmmTMB(reformulate(c(vars, levels_above), outcome), data = data,
            family = binomial(), weights = w),
    warning = function(e) {
      if (grepl("non-integer #successes", conditionMessage(e))) invokeRestart("muffleWarning")
    })
}

# Cluster variance (with standard error), ICC, MOR and AIC of a multilevel model
cluster_variation <- function(model) {
  theta <- summary(model$sdr, "fixed")["theta", ]    # log of the standard deviation
  v <- exp(2 * theta[[1]])
  data.frame(variance = v, se = 2 * v * theta[[2]], icc = v / (v + pi^2 / 3),
             mor = exp(sqrt(2 * v) * qnorm(0.75)), aic = AIC(model))
}

# Odds ratios with 95% CI of a model, one row per category. The reference
# category (first level of the factor) has an odds ratio of 1
odds_ratios <- function(model, data, vars) {
  if (inherits(model, "glmmTMB")) {
    b <- summary(model)$coefficients$cond
    t <- qnorm(0.975)
  } else {
    b <- coef(summary(model))
    t <- qt(0.975, model$df.residual)
  }
  bind_rows(lapply(vars, function(v) {
    r <- b[match(paste0(v, levels(data[[v]])), rownames(b)), , drop = FALSE]
    data.frame(variable = v, category = levels(data[[v]]), or = coalesce(exp(r[, 1]), 1),
               low = exp(r[, 1] - t * r[, 2]), high = exp(r[, 1] + t * r[, 2]),
               p = r[, 4], row.names = NULL)
  }))
}

# ---- Tables -------------------------------------------------------------------------------

# Text for the tables: "3.08 (2.77-3.43)", p values, numbers with a comma
num    <- function(x, digits) {
  formatC(round(x, digits) + 0, format = "f", digits = digits, big.mark = ",")   # + 0: no "-0.00"
}
fmt_ci <- function(x, low, high, digits = 2, to = "-") {
  ifelse(is.na(low), num(x, digits),
         paste0(num(x, digits), " (", num(low, digits), to, num(high, digits), ")"))
}
fmt_p  <- function(p) ifelse(is.na(p), "", ifelse(p < 0.001, "<0.001", num(p, 3)))
stars  <- function(p) {
  ifelse(is.na(p), "", ifelse(p < 0.001, "***", ifelse(p < 0.01, "**", ifelse(p < 0.05, "*", ""))))
}

# Rows of the tables: every variable with the categories of both countries
table_rows <- function(children, vars = model_vars) {
  bind_rows(lapply(vars, function(v) {
    x <- union(levels(children$Bangladesh[[v]]), levels(children$Nepal[[v]]))
    x <- c(setdiff(x, "Other"), intersect(x, "Other"))
    data.frame(variable = v, label = var_labels[[v]], category = x)
  }))
}

# Prints a table in the terminal. If the values of the first column repeat (a variable or a
# country), they become headings with their rows below
print_table <- function(table, title) {
  if (!is.data.frame(table)) table <- data.frame(number = names(table), value = unname(table))
  table <- select(ungroup(table), !any_of(c("variable", "component")))    # names for the code
  m <- as.matrix(mutate(table, across(everything(), function(x) coalesce(as.character(x), ""))))
  if (anyDuplicated(m[, 1])) {
    group <- factor(m[, 1], levels = unique(m[, 1]))
    m <- m[, -1]
    # A column with one value for each group (a p value) is shown next to the heading
    values   <- function(x) unique(x[x != ""])
    by_group <- apply(m, 2, function(x) all(lengths(tapply(x, group, values)) <= 1))
    m <- do.call(rbind, lapply(levels(group), function(g) {
      rows <- m[group == g, , drop = FALSE]
      if (rows[1, 1] == g) return(rows)                                   # "All children"
      heading <- ifelse(by_group, rows[1, ], "")
      heading[1] <- g
      rows[, by_group] <- ""
      rows[, 1] <- paste0("  ", rows[, 1])
      rbind(heading, rows)
    }))
  }
  # Long column names on several lines, so that the table is not too wide
  row_names <- m[, 1]
  m <- m[, -1, drop = FALSE]
  width  <- pmax(apply(nchar(m), 2, max), 11)
  header <- Map(function(name, w) strwrap(strsplit(name, "(?<=:) ", perl = TRUE)[[1]], w + 1),
                colnames(m), width)
  lines  <- max(lengths(header))
  header <- sapply(header, function(h) c(rep("", lines - length(h)), h))
  m <- rbind(matrix(header, nrow = lines), strrep("-", width), m)
  dimnames(m) <- list(c(rep("", lines + 1), row_names), rep("", ncol(m)))
  cat("\n", title, "\n", sep = "")
  print(m, quote = FALSE, right = FALSE, max = 1e5)
}

# Saves a table as a csv file
save_table <- function(table, name) {
  file <- file.path(folders$tables, paste0(name, ".csv"))
  write.csv(table, file, row.names = FALSE, na = "")
  message("saved: ", file.path(config$folders$tables, basename(file)))
}

# Numbers that the paper gives in the text: a named vector, saved as a table
save_numbers <- function(x, name) {
  save_table(data.frame(number = names(x), value = unname(x)), name)
}
