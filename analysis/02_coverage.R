# 02_coverage.R
# Coverage of birth registration: Table 1 and the numbers of the text.
# Needs data/processed/children.rds from 01_data.R.

source(here::here("analysis", "00_setup.R"))
children <- readRDS(children_file)
designs  <- lapply(children, survey_design)
numbers  <- c()

# ---- Coverage in each country ----------------------------------------------------------

overall <- lapply(designs, percent_ci)
for (country in names(designs)) {
  design <- designs[[country]]
  # Between the end of the legal period of registration and six months of age
  legal_days <- c(Bangladesh = 45, Nepal = 35)[[country]]
  early <- subset(design, age_days > legal_days & age_days <= 182)
  cert  <- percent_ci(design, "certificate")
  e     <- percent_ci(early)
  knows <- percent_ci(design, "knows_how")
  numbers[paste(country, "- registered, %")] <-
    with(overall[[country]], fmt_ci(pct, low, high, 1))
  numbers[paste(country, "- has a birth certificate, %")] <- num(cert$pct, 1)
  numbers[paste(country, "- registered, end of the legal period to six months, %")] <-
    fmt_ci(e$pct, e$low, e$high, 1)
  numbers[paste(country, "- not registered: respondent knows how to register, %")] <-
    num(knows$pct, 1)
}
numbers["Nepal - Bangladesh, points"] <- num(overall$Nepal$pct - overall$Bangladesh$pct, 1)

# ---- Table 1: characteristics of the children and coverage ----------------------------------

# Groups are described in the larger sample; birth order and internet use for the
# children who have this information
all_children <- data.frame(variable = "all", label = "All children", category = "All children")
table1 <- bind_rows(all_children, table_rows(children))
for (country in names(designs)) {
  larger <- subset(designs[[country]], in_full)
  by <- bind_rows(mutate(overall[[country]], variable = "all", category = "All children",
                         share = 100, p = NA),
                  lapply(model_vars, function(v) percent_by(larger, v)))
  by <- transmute(by, variable, category,
                  "{country}: n (%)" := paste0(num(n, 0), " (", num(share, 1), ")"),
                  "{country}: registered, % (95% CI)" := fmt_ci(pct, low, high, 1),
                  "{country}: p value" := fmt_p(p))
  table1 <- left_join(table1, by, by = c("variable", "category"))
}
print_table(table1, "Table 1. Characteristics of the children and birth registration coverage")
save_table(table1, "table1")
print_table(numbers, "Coverage: numbers in the text")
save_numbers(numbers, "numbers_02_coverage")
