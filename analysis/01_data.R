# 01_data.R
# Reads the raw MICS files, merges them and makes the variables of the paper.
# Result: data/processed/children.rds, a list with one data frame for each country and one
# row for every child with a completed interview.
#
# Files of each survey: ch (children under five), hh (households), hl (household
# members), wm (women aged 15-49), bh (birth history).

source(here::here("analysis", "00_setup.R"))

# ---- 1. Read and merge the files of one country -------------------------------------

read_file <- function(country, file, vars) {
  folder <- if (country == "Bangladesh") folders$raw_bangladesh else folders$raw_nepal
  haven::read_sav(file.path(folder, paste0(file, ".sav")), col_select = any_of(vars)) |>
    mutate(across(everything(), as.numeric))
}

# HH1 = cluster, HH2 = household. UF4 = line number of the person who answered the
# questionnaire: the mother, or the main caretaker if the mother is not in the household
read_country <- function(country) {
  ch <- read_file(country, "ch", c(
    "HH1", "HH2", "LN", "UF4", "UF17",             # child, respondent, result
    "chweight", "stratum", "PSU",                  # sample design
    "BR1", "BR2", "BR3",                           # birth registration
    "CAGE", "CAGED", "HL4",                        # age in months and days, sex
    "melevel", "melevel1", "melevel2",             # education of the mother
    "windex5", "wscore", "HH6", "HH7", "HH7A"))    # wealth, residence, region, district
  hh <- read_file(country, "hh", c("HH1", "HH2", "HHSEX", "HH48", "HC1A", "HC2"))
  hl <- read_file(country, "hl", c("HH1", "HH2", "HL1", "HL6")) |>
    rename(UF4 = HL1)                                                  # HL6 = age
  wm <- read_file(country, "wm", c("HH1", "HH2", "LN", "WM17", "IC10", "IC11", "MN20"))
  bh <- read_file(country, "bh", c("HH1", "HH2", "LN", "BHLN", "BH8", "brthord"))

  # Birth order comes from the birth history; BH8 is the line number of the child.
  # Place of birth (MN20) was asked only about the last birth of the woman.
  births <- bh |>
    left_join(select(wm, HH1, HH2, LN, MN20), by = c("HH1", "HH2", "LN"),
              relationship = "many-to-one") |>
    group_by(HH1, HH2, LN) |>
    mutate(MN20 = ifelse(BHLN == max(BHLN), MN20, NA)) |>
    ungroup() |>
    filter(BH8 > 0) |>
    select(HH1, HH2, LN = BH8, brthord, MN20)

  # "many-to-one" stops with an error if a child would match two rows
  ch |>
    left_join(hh, by = c("HH1", "HH2"), relationship = "many-to-one") |>
    left_join(hl, by = c("HH1", "HH2", "UF4"), relationship = "many-to-one") |>
    left_join(select(wm, HH1, HH2, UF4 = LN, WM17, IC10, IC11), by = c("HH1", "HH2", "UF4"),
              relationship = "many-to-one") |>
    left_join(births, by = c("HH1", "HH2", "LN"), relationship = "one-to-one")
}

raw <- list(Bangladesh = read_country("Bangladesh"), Nepal = read_country("Nepal"))

# Every child with a completed interview has an answer to the first registration question
stopifnot(sapply(raw, function(d) all(d$BR1[d$UF17 == 1] %in% c(1, 2, 3, 8))))

numbers <- c()
for (country in names(raw)) {
  numbers[paste(country, "- response rate, %")] <- num(100 * mean(raw[[country]]$UF17 == 1), 1)
}

# ---- 2. Variables with the same codes in both countries --------------------------------

# Factor with the reference category first; codes that are not named become missing
recode <- function(x, ...) {
  groups <- list(...)
  out <- rep(NA_character_, length(x))
  for (g in names(groups)) out[x %in% groups[[g]]] <- g
  factor(out, levels = names(groups))
}

make_variables <- function(d) {
  d |>
    filter(UF17 == 1) |>                                       # completed interviews
    transmute(
      HH1, HH2,
      psu = PSU, stratum, cluster = HH1, household = HH2, weight = chweight, district = HH7A,

      # Outcome. BR1 (certificate): 1 seen, 2 not seen, 3 no, 8 do not know.
      # BR2 (registered with the authority; asked if no certificate): 1 yes.
      # "Do not know" counts as not registered, as in the MICS indicator.
      registered  = as.integer(BR1 %in% c(1, 2) | BR2 %in% 1),
      certificate = as.integer(BR1 %in% c(1, 2)),
      # BR3: does the respondent know how to register a birth? (not registered)
      knows_how   = ifelse(BR3 %in% c(1, 2), as.integer(BR3 == 1), NA),

      age_days    = ifelse(CAGED >= 9999, NA, CAGED),
      age_group   = cut(CAGE, c(0, 12, 24, 36, 48, 60), right = FALSE,
                        labels = c("0-11", "12-23", "24-35", "36-47", "48-59")),
      sex   = recode(HL4, Male = 1, Female = 2),
      birth_order = recode(brthord, First = 1, "Second or third" = 2, "Fourth or higher" = 3:4),
      mother_age  = cut(ifelse(HL6 >= 98, NA, HL6), c(0, 25, 35, Inf), right = FALSE,
                        labels = c("Under 25", "25-34", "35 or older")),
      # Internet at least once a week. IC10 = 2: never used it. IC11: 0 not at all,
      # 1 less than once a week, 2 at least once a week, 3 almost every day.
      # Missing if the respondent has no completed women's interview.
      internet_use    = recode(ifelse(WM17 %in% 1, ifelse(IC10 %in% 2, 0, IC11), NA),
                           No = 0:1, Yes = 2:3),
      head_sex    = recode(HHSEX, Male = 1, Female = 2),
      hh_size     = cut(HH48, c(1, 5, 7, Inf), right = FALSE, labels = c("1-4", "5-6", "7 or more")),
      wealth      = recode(windex5, Poorest = 1, Second = 2, Middle = 3, Fourth = 4, Richest = 5),
      area   = recode(HH6, Urban = 1, Rural = 2),
      birth_place = recode(MN20, "Home or other" = c(11, 12, 96), "Public facility" = 21:26,
                           "Private or NGO facility" = c(31:36, 41:46)),
      HH7, HC1A, HC2 = if ("HC2" %in% names(d)) HC2 else NA,   # used in the next part
      age_months = CAGE, mother_age_years = ifelse(HL6 >= 98, NA, HL6), hh_members = HH48,
      wealth_score = wscore,                                   # for 06_assumption_checks.R
      melevel  = if ("melevel" %in% names(d)) melevel else NA,
      melevel1 = if ("melevel1" %in% names(d)) melevel1 else NA,
      melevel2 = if ("melevel2" %in% names(d)) melevel2 else NA)
}
children <- lapply(raw, make_variables)

# ---- 3. Variables with different codes in the two countries ------------------------------

# Education by grade: primary = grades 1-5, secondary = grades 6-12.
# In Nepal the level "basic" (grades 1-8, melevel1 = 1) is split with melevel2.
city_corporations <- c("Dhaka North City Corporation" = 25, "Dhaka South City Corporation" = 20,
                       "Chattogram City Corporation" = 16)
children$Bangladesh <- children$Bangladesh |>
  mutate(
    mother_educ = recode(melevel, None = 0, Primary = 1, Secondary = 2:4, Higher = 5),
    religion    = recode(HC1A, Islam = 1, Hinduism = 2, Other = c(3, 4, 6, 7)),
    region      = recode(HH7, Dhaka = 30, Barishal = 10, Chattogram = 20, Khulna = 40,
                         Mymensingh = 45, Rajshahi = 50, Rangpur = 55, Sylhet = 60),
    # Type of place: city corporations have their own district code
    place = case_when(area == "Rural" ~ "Rural areas",
                      district %in% city_corporations ~
                        names(city_corporations)[match(district, city_corporations)],
                      .default = "Other urban areas") |>
      factor(levels = c("Rural areas", "Other urban areas", names(city_corporations))))

# Child Grant in Nepal: all children under five in 25 districts (Bhoosal and Paudel
# 2024, Table 1), and Dalit children in the other districts (castes on the list of
# the National Dalit Commission).
grant_districts <- c(
  15:21,             # Saptari, Siraha, Dhanusa, Mahottari, Sarlahi, Rautahat, Bara
  25, 47, 48, 55,    # Rasuwa, Rukum East, Rolpa, Kapilbastu
  59:63,             # Dolpa, Mugu, Humla, Jumla, Kalikot
  64:67,             # Dailekh, Jajarkot, Rukum West, Salyan
  69, 70, 72, 74, 75)  # Bajura, Bajhang, Baitadi, Doti, Achham
dalit_castes <- c(
  6, 11, 14, 17, 20, 22,         # Bishwokarma, Pariyar, Mijar, Chamar, Musahar, Dusadh
  33, 34, 39, 50, 73, 74,        # Tatma, Khatwe, Dhobi, Bantar, Kori, Dom
  88, 92, 98, 105, 114,          # Badi, Khatik, Gaine, Sarbaria, Dhankar
  120, 121, 124, 129, 132)       # Halkhor, Natuwa, Dhandi, Chidimar, Kalar
children$Nepal <- children$Nepal |>
  mutate(
    mother_educ = case_when(melevel1 %in% c(-1, 0) ~ "None",
                            melevel1 == 1 & melevel2 == 2 ~ "Primary",
                            melevel1 == 1 & melevel2 == 3 ~ "Secondary",
                            melevel1 == 4 ~ "Secondary",
                            melevel1 == 7 ~ "Higher") |>
      factor(levels = c("None", "Primary", "Secondary", "Higher")),
    religion = recode(HC1A, Hinduism = 1, Buddhism = 2, Islam = 3, Other = c(4:10, 96, 97)),
    region   = recode(HH7, Bagmati = 3, Koshi = 1, Madhesh = 2, Gandaki = 4, Lumbini = 5,
                      Karnali = 6, Sudurpashchim = 7),
    all_eligible = factor(ifelse(district %in% grant_districts, "Yes", "No")),
    dalit        = factor(ifelse(HC2 %in% dalit_castes, "Yes", "No")),
    grant = case_when(all_eligible == "Yes" ~ "Eligible: any child, 25 districts",
                      dalit == "Yes" ~ "Eligible: Dalit child, other districts",
                      .default = "Not eligible") |>
      factor(levels = c("Not eligible", "Eligible: Dalit child, other districts",
                        "Eligible: any child, 25 districts")))

# ---- 4. Community variables ------------------------------------------------------------------

# A cluster is "High" when the share of its children in the given groups is above the
# national median of the clusters
high_cluster <- function(x, groups, cluster) {
  share <- tapply(x %in% groups & !is.na(x), cluster, sum) / tapply(!is.na(x), cluster, sum)
  high  <- share > median(share, na.rm = TRUE)
  factor(ifelse(high[as.character(cluster)], "High", "Low"), levels = c("Low", "High"))
}
children <- lapply(children, function(d) {
  mutate(d,
    comm_educ    = high_cluster(mother_educ, c("Secondary", "Higher"), cluster),
    comm_poverty = high_cluster(wealth, c("Poorest", "Second"), cluster))
})

# ---- 5. Common wealth index (only for one sensitivity analysis) ----------------------------------

# The MICS wealth index is made separately in each country. Here one index is made for
# both: the first principal component of 31 items that were asked in the same way.
read_items <- function(country) {
  # Yes/no items; bed, fan and microwave oven have different numbers in the two surveys
  own <- if (country == "Bangladesh") c(bed = "HC7C", fan = "HC9F", microwave = "HC9G") else
    c(bed = "HC7G", fan = "HC9E", microwave = "HC9C")
  yes_no <- c(own, phone = "HC7A", radio = "HC7B", sofa = "HC7F", electricity = "HC8",
              tv = "HC9A", fridge = "HC9B", washing = "HC9D", blender = "HC9H",
              watch = "HC10A", bicycle = "HC10B", motorcycle = "HC10C", cart = "HC10D",
              computer = "HC11", mobile = "HC12", smartphone = "HC12A", internet = "HC13",
              land = "HC15", animals = "HC17", bank = "HC19", mobile_money = "HC20")
  other <- c("HC14", "HC4", "HC5", "HC6", "WS1", "WS11", "EU1", "HC3", "HH48")
  d <- read_file(country, "hh", c("HH1", "HH2", "HH46", unname(yes_no), other)) |>
    filter(HH46 == 1)

  items <- as.data.frame(lapply(yes_no, function(v) c(1, 0)[match(d[[v]], c(1, 2))]))
  # Questions that were skipped count as "no"
  for (v in c("tv", "fridge", "washing", "fan", "microwave", "blender")) {
    items[[v]][is.na(d[[yes_no[[v]]]]) & items$electricity %in% 0] <- 0
  }
  items$smartphone[is.na(d$HC12A) & items$mobile %in% 0] <- 0
  # Housing: 1 if the code is in the list, missing if the answer is missing
  is_in <- function(x, codes, missing = 99) ifelse(is.na(x) | x == missing, NA, x %in% codes)
  items <- mutate(items,
    own_dwelling = is_in(d$HC14, 1, missing = 9),
    good_floor   = is_in(d$HC4, 31:35), good_roof = is_in(d$HC5, 31:36),
    good_wall    = is_in(d$HC6, 31:36), piped_water = is_in(d$WS1, 11:12),
    flush_toilet = is_in(d$WS11, c(11:15, 18)), clean_stove = is_in(d$EU1, 1:5),
    crowding     = d$HH48 / ifelse(d$HC3 %in% c(0, 99), NA, d$HC3))   # members per room
  # Other missing values take the mean of the country
  items <- mutate(items, across(everything(), \(x) coalesce(as.numeric(x), mean(x, na.rm = TRUE))))
  cbind(select(d, HH1, HH2), items)
}
items <- bind_rows(Bangladesh = read_items("Bangladesh"), Nepal = read_items("Nepal"),
                   .id = "country")
X  <- as.matrix(select(items, -country, -HH1, -HH2))
w  <- 1 / table(items$country)[items$country]                 # same weight for each country
cv <- cov.wt(X, wt = as.numeric(w / sum(w)), cor = TRUE)
loading <- eigen(cv$cor, symmetric = TRUE)$vectors[, 1]
loading <- loading * sign(loading[colnames(X) == "fridge"])   # higher score = richer
items$score <- drop(scale(X, cv$center, sqrt(diag(cv$cov))) %*% loading)

both <- bind_rows(children, .id = "country") |>
  left_join(select(items, country, HH1, HH2, score), by = c("country", "HH1", "HH2"),
            relationship = "many-to-one")
# Quintiles of the children of both countries together, weighted by the child weight
o    <- order(both$score)
cum  <- cumsum(both$weight[o]) / sum(both$weight)
cuts <- sapply(1:4 / 5, function(q) both$score[o][which(cum >= q)[1]])
both$wealth_common <- cut(both$score, c(-Inf, cuts, Inf), labels = levels(both$wealth))
both$comm_poverty_common <- high_cluster(both$wealth_common, c("Poorest", "Second"),
                                         paste(both$country, both$cluster))
for (country in names(children)) {
  children[[country]]$wealth_common       <- both$wealth_common[both$country == country]
  children[[country]]$comm_poverty_common <- both$comm_poverty_common[both$country == country]
}

# ---- 6. Samples ------------------------------------------------------------------------------------

# in_full: complete on all variables except birth order and internet use (some
# children cannot be linked to these two). in_main: complete on all variables.
children <- Map(function(d, country) {
  d |>
    mutate(
      country     = factor(country, levels = c("Bangladesh", "Nepal")),
      psu         = paste(country, psu, sep = "_"),       # unique in both countries
      stratum     = paste(country, stratum, sep = "_"),
      in_full = complete.cases(d[setdiff(model_vars, c("birth_order", "internet_use"))]),
      in_main = complete.cases(d[model_vars])) |>
    select(-HH1, -HH2, -HH7, -HC1A, -HC2, -starts_with("melevel"))
}, children, names(children))

# Numbers published in the survey reports: stop if the data do not match
stopifnot(nrow(children$Bangladesh) == 23357, nrow(children$Nepal) == 5867)

for (country in names(children)) {
  d <- children[[country]]
  numbers[paste(country, "- clusters")] <- num(n_distinct(read_file(country, "hh", "HH1")$HH1), 0)
  numbers[paste(country, "- completed interviews")] <- num(nrow(d), 0)
  numbers[paste(country, "- larger sample")]        <- num(sum(d$in_full), 0)
  numbers[paste(country, "- main analytic sample")] <- num(sum(d$in_main), 0)
  numbers[paste(country, "- left out of the models, %")] <- num(100 * mean(!d$in_main), 1)
}
saveRDS(children, children_file)
print_table(numbers, "Samples (Fig. 1 and text)")
save_numbers(numbers, "numbers_01_samples")
