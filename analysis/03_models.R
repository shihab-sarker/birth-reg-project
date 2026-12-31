# 03_models.R
# Regression models: Tables 2, 3 and S1, and the pooled model of both countries.
# Needs data/processed/children.rds from 01_data.R.

source(here::here("analysis", "00_setup.R"))
children <- readRDS(children_file)
designs  <- lapply(children, function(d) subset(survey_design(d), in_main))
numbers  <- c()

# ---- 1. Survey-weighted logistic model of each country (Table 2) ---------------------------

logistic <- lapply(designs, fit_logistic, vars = model_vars)
or_logistic <- Map(function(m, d) odds_ratios(m, d, model_vars), logistic, children)

table2 <- table_rows(children)
for (country in names(children)) {
  column <- transmute(or_logistic[[country]], variable, category,
                      "{country}: AOR (95% CI)" := fmt_ci(or, low, high),
                      "{country}: p value" := fmt_p(p))
  table2 <- left_join(table2, column, by = c("variable", "category"))
}
print_table(table2, "Table 2. Adjusted odds ratios of birth registration, survey-weighted models")
save_table(table2, "table2")

# Community poverty in Nepal without household wealth in the model
vars <- setdiff(model_vars, "wealth")
r <- odds_ratios(fit_logistic(designs$Nepal, vars), children$Nepal, "comm_poverty")[2, ]
numbers["Nepal - AOR of high community poverty without wealth"] <- fmt_ci(r$or, r$low, r$high)

# ---- 2. Pooled model of both countries ---------------------------------------------------------

both   <- bind_rows(children)
pooled <- subset(survey_design(both), in_main)

m <- fit_logistic(pooled, c(common_vars, "country"))
r <- odds_ratios(m, both, "country")[2, ]
numbers["Nepal against Bangladesh, AOR"] <- fmt_ci(r$or, r$low, r$high)

# Adjusted difference: mean predicted probability if all children lived in Nepal minus
# the mean if all lived in Bangladesh, with the delta method for the CI
adjusted_difference <- function(model, design, var) {
  w <- weights(design) / sum(weights(design))
  at <- function(level) {
    d <- design$variables
    d[[var]] <- factor(level, levels = levels(d[[var]]))
    X <- model.matrix(delete.response(terms(model)), d)
    p <- plogis(drop(X %*% coef(model)))
    list(mean = sum(w * p), gradient = colSums(X * w * p * (1 - p)))
  }
  a <- at(levels(design$variables[[var]])[2])
  b <- at(levels(design$variables[[var]])[1])
  g <- a$gradient - b$gradient
  est <- a$mean - b$mean
  se  <- sqrt(drop(g %*% vcov(model) %*% g))
  t   <- qt(0.975, model$df.residual)
  100 * c(est = est, low = est - t * se, high = est + t * se)
}
r <- adjusted_difference(m, pooled, "country")
numbers["Nepal - Bangladesh, adjusted difference in points"] <-
  fmt_ci(r[["est"]], r[["low"]], r[["high"]], 1)

# Does the link with registration differ between the countries? One Wald test for each
# variable x country interaction, with the Holm correction
m <- fit_logistic(pooled, c(common_vars, "country", paste0(common_vars, ":country")))
interactions <- data.frame(variable = common_vars, p = sapply(common_vars, function(v) {
  regTermTest(m, reformulate(paste0(v, ":country")))$p[1]
}))
interactions$holm <- p.adjust(interactions$p, "holm")

# ---- 3. Multilevel models of each country (Table 3 and Table S1) -----------------------------------

models <- list("Model 0" = "1",                              # no variables
               "Model 1" = names(child_household_vars),      # child, mother, household
               "Model 2" = names(community_vars),            # community
               "Model 3" = model_vars)                       # all
multilevel <- lapply(children, function(d) {
  lapply(models, function(vars) fit_multilevel(subset(d, in_main), vars))
})

table3 <- bind_rows(lapply(names(multilevel), function(country) {
  v <- bind_rows(lapply(multilevel[[country]], cluster_variation), .id = "model")
  v <- transmute(v, model,
    "Cluster variance (SE)" = paste0(num(variance, 3), " (", num(se, 3), ")"),
    ICC = num(icc, 3), MOR = num(mor, 2),
    "PCV (%)" = ifelse(model == "Model 0", "Reference",
                       num(100 * (variance[1] - variance) / variance[1], 1)),
    AIC = num(aic, 1))
  out <- t(v[-1])
  colnames(out) <- v$model
  data.frame(country, measure = rownames(out), out, check.names = FALSE)
}))
print_table(table3, "Table 3. Variation in birth registration between communities, multilevel models")
save_table(table3, "table3")

# ICC without weights. In Bangladesh the weight is the same for all children of a
# cluster, so the scaled weights are 1 and nothing changes
m <- fit_multilevel(subset(children$Nepal, in_main), weighted = FALSE)
numbers["Nepal - ICC of Model 0 without weights"] <- num(cluster_variation(m)$icc, 3)

or_multilevel <- Map(function(m, d) odds_ratios(m[["Model 3"]], d, model_vars),
                     multilevel, children)
tableS1 <- table_rows(children)
for (country in names(children)) {
  column <- transmute(or_multilevel[[country]], variable, category,
                      "{country}: AOR (95% CI)" := paste0(fmt_ci(or, low, high), stars(p)))
  tableS1 <- left_join(tableS1, column, by = c("variable", "category"))
}
tableS1 <- left_join(tableS1, transmute(interactions, variable,
  "interaction with country: p value (Holm)" = paste0(fmt_p(p), " (", fmt_p(holm), ")")),
  by = "variable")
print_table(tableS1, "Table S1. Adjusted odds ratios, multilevel models (* p<0.05, ** p<0.01, *** p<0.001)")
save_table(tableS1, "tableS1")

saveRDS(list(logistic = or_logistic, multilevel = lapply(multilevel, function(m) {
  lapply(m[c("Model 0", "Model 3")], cluster_variation)
})), models_file)
print_table(numbers, "Models: numbers in the text")
save_numbers(numbers, "numbers_03_models")
