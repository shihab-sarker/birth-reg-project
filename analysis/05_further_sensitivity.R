# 05_further_sensitivity.R
# Further analyses (Table 5: city corporations of Bangladesh, Child Grant in Nepal,
# place of birth) and sensitivity analyses of the regression models (Table S4).
# Needs the files that 01_data.R and 03_models.R save in data/processed/.

source(here::here("analysis", "00_setup.R"))
children <- readRDS(children_file)
main_models <- readRDS(models_file)
numbers <- c()

# ---- 1. Type of place in Bangladesh and eligibility for the Child Grant in Nepal (Table 5) ------

group_table <- function(country, group, vars) {
  design <- survey_design(children[[country]])
  model  <- fit_logistic(subset(design, in_main), c(vars, group))
  left_join(percent_by(subset(design, in_full), group),
            select(odds_ratios(model, children[[country]], group), category, or, or_low = low,
                   or_high = high, or_p = p), by = "category") |>
    transmute(country, group = category, "n (%)" = paste0(num(n, 0), " (", num(share, 1), ")"),
              "Registered, % (95% CI)" = fmt_ci(pct, low, high, 1),
              "AOR (95% CI)" = fmt_ci(or, or_low, or_high), "p value" = fmt_p(or_p))
}
table5 <- bind_rows(
  group_table("Bangladesh", "place", setdiff(model_vars, "area")),   # place replaces residence
  group_table("Nepal", "grant", model_vars))
print_table(table5, "Table 5. Birth registration by type of place and by eligibility for the Child Grant")
save_table(table5, "table5")

# ---- 2. Bangladesh: the three city corporations together ----------------------------------------------

children$Bangladesh <- mutate(children$Bangladesh,
  in_city = grepl("City Corporation", place),
  urban   = area == "Urban")
bd <- survey_design(children$Bangladesh)
x <- percent_ci(subset(bd, in_full & in_city))
numbers["Three city corporations together, registered, %"] <- num(x$pct, 1)
x <- difference_ci(subset(bd, in_main), "urban")
numbers["Urban - rural, points"] <- fmt_ci(x$diff, x$low, x$high, to = " to ")
x <- difference_ci(subset(bd, in_main & !in_city), "urban")
numbers["Urban - rural without the three city corporations, points"] <-
  fmt_ci(x$diff, x$low, x$high, to = " to ")

# ---- 3. Nepal: Child Grant ------------------------------------------------------------------------------

children$Nepal <- mutate(children$Nepal,
  eligible = factor(ifelse(grant == "Not eligible", "Not eligible", "Eligible")))
np <- survey_design(children$Nepal)
x <- percent_by(subset(np, in_full & age_group == "0-11"), "eligible")
numbers[paste("Infants in Nepal, registered, % -", x$category)] <- num(x$pct, 1)

# Dalit caste should matter only where it decides eligibility: test of the interaction
m <- fit_logistic(subset(np, in_main), c(model_vars, "all_eligible * dalit"))
numbers["Interaction of Dalit caste and type of district, p value"] <-
  fmt_p(tail(coef(summary(m))[, 4], 1))

# Children in Nepal who are not eligible against all children in Bangladesh
both <- bind_rows(children) |> mutate(nepal = country == "Nepal")
x <- difference_ci(subset(survey_design(both), !nepal | grant == "Not eligible"), "nepal")
numbers["Not eligible in Nepal - Bangladesh, points"] <- fmt_ci(x$diff, x$low, x$high, 1)

# ---- 4. Place of birth (last births, children under two years) ---------------------------------------------

for (country in names(children)) {
  d <- mutate(children[[country]], in_analysis = in_main & !is.na(birth_place) &
                age_group %in% c("0-11", "12-23"))
  design <- subset(survey_design(d), in_analysis)
  design$variables$age_group <- droplevels(design$variables$age_group)
  m <- fit_logistic(design, c(model_vars, "birth_place"))
  numbers[paste(country, "- place of birth, p value")] <- fmt_p(regTermTest(m, ~birth_place)$p[1])
}

# ---- 5. Sensitivity analyses of the regression models (Table S4) ----------------------------------------------

# Outcome, variables and children of each analysis
analyses <- list(
  "Birth certificate as outcome" = list(outcome = "certificate", vars = model_vars,
    keep = function(d) d$in_main),
  "Infants (0-11 months)" = list(outcome = "registered", vars = setdiff(model_vars, "age_group"),
    keep = function(d) d$in_main & d$age_group == "0-11"),
  "Larger sample" = list(outcome = "registered",
    vars = setdiff(model_vars, c("birth_order", "internet_use")),
    keep = function(d) d$in_full))

# Rows of the table: one category of each of these variables
shown <- c(age_group = "48-59", birth_order = "Fourth or higher", mother_educ = "Higher",
           internet_use = "Yes", wealth = "Richest", area = "Rural", comm_educ = "High",
           comm_poverty = "High")
rows <- data.frame(variable = names(shown), category = shown)
column <- function(or, null, full) {
  or <- left_join(rows, or, by = c("variable", "category"))
  data.frame(row = c(paste0(var_labels[names(shown)], ": ", shown),
                     "ICC, null model", "ICC, full model", "MOR, full model"),
             value = c(ifelse(is.na(or$or), "", fmt_ci(or$or, or$low, or$high)),
                       num(null$icc, 3), num(full$icc, 3), num(full$mor, 2)))
}

tableS4 <- bind_rows(lapply(names(children), function(country) {
  d <- children[[country]]
  v <- main_models$multilevel[[country]]
  out <- column(main_models$logistic[[country]], v[["Model 0"]], v[["Model 3"]])
  names(out)[2] <- "Main analysis"
  for (name in names(analyses)) {
    a <- analyses[[name]]
    d$keep <- a$keep(d)
    design <- subset(survey_design(d), keep)
    or   <- odds_ratios(fit_logistic(design, a$vars, a$outcome), d, a$vars)
    null <- cluster_variation(fit_multilevel(filter(d, keep), outcome = a$outcome))
    full <- cluster_variation(fit_multilevel(filter(d, keep), a$vars, a$outcome))
    out[[name]] <- column(or, null, full)$value
  }
  cbind(country, out)
}))
print_table(tableS4, "Table S4. Main results of the models in the sensitivity analyses, AOR (95% CI)")
save_table(tableS4, "tableS4")
print_table(numbers, "Further analyses: numbers in the text")
save_numbers(numbers, "numbers_05_further")
