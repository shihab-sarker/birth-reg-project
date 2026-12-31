# 04_decomposition.R
# Fairlie decomposition of the difference in birth registration between Nepal and
# Bangladesh and within each country: Tables 4, S2 and S3 and Fig. 2.
# Needs data/processed/children.rds from 01_data.R. This is the slow script (see README.md).

source(here::here("analysis", "00_setup.R"))
library(future.apply)     # runs the repetitions on several processor cores
library(ggplot2)
plan(multisession, workers = n_cores)

children <- readRDS(children_file)
both <- bind_rows(children)
both$nepal <- both$country == "Nepal"

# ---- 1. The method (Fairlie 2005) ----------------------------------------------------------
#
# Difference = coverage of group 1 - coverage of group 0.
# With the coefficients of a logistic model, the explained part is the difference between
# the mean predicted probabilities of the two groups. To find the contribution of each
# variable, the children of the two groups are ranked by predicted probability and
# matched one to one. Then the values of group 1 are replaced by those of group 0, one
# variable after another; the change in the mean probability at each step is the
# contribution of that variable. It depends on the order of the variables, so the order
# is random and the results are averaged over many repetitions.

# Weighted logistic regression (Newton-Raphson). Same estimates as glm(), but fast
# enough to be repeated in every bootstrap replicate
fit_logit <- function(X, y, w, beta = rep(0, ncol(X))) {
  for (i in 1:25) {
    p <- plogis(drop(X %*% beta))
    step <- drop(solve(crossprod(X * sqrt(w * p * (1 - p))), crossprod(X, w * (y - p))))
    beta <- beta + step
    if (max(abs(step)) < 1e-8) return(beta)
  }
  stop("the logistic model did not converge")
}

# Weights of one bootstrap replicate (Rao and Wu 1988): in a stratum with n clusters,
# n - 1 clusters are drawn with replacement, and the weight of a cluster is multiplied
# by n / (n - 1) and by the number of times it was drawn.
# n_clusters: clusters in each stratum of the whole survey
bootstrap_weights <- function(w, cluster, stratum, n_clusters) {
  first <- !duplicated(cluster)
  times <- numeric(sum(first))
  for (rows in split(seq_along(times), stratum[first])) {
    n <- n_clusters[[stratum[first][rows[1]]]]
    times[rows] <- if (n == 1) 1 else
      tabulate(sample.int(n, n - 1, replace = TRUE), n)[seq_along(rows)] * n / (n - 1)
  }
  w * times[match(cluster, cluster[first])]
}

# Contributions for matched children: row i of Z1 (group 1) belongs to row i of Z0.
# Z has one column for each variable: its part of the linear predictor
contributions <- function(constant, Z1, Z0, order) {
  eta <- constant + rowSums(Z1)
  before <- mean(plogis(eta))
  out <- numeric(ncol(Z1))
  for (k in order) {
    eta <- eta - Z1[, k] + Z0[, k]
    after <- mean(plogis(eta))
    out[k] <- before - after
    before <- after
  }
  out
}

# The decomposition with its confidence intervals.
# data:   all completed interviews
# group:  TRUE = group 1, FALSE = group 0, NA = not in this analysis
# vars:   variables of the logistic model
# coef_from: "both" = coefficients of the pooled sample, from a model that includes the
#         group; for the predictions the group is set to 0.5 for everyone.
#         "group1" or "group0" = coefficients of that group only
# Result: a data frame in percentage points, one row for the difference, the explained
#         part, the unexplained part and each variable
fairlie <- function(data, group, vars, outcome = "registered", coef_from = "both") {
  n_clusters <- tapply(data$psu, data$stratum, n_distinct)
  data$group <- group
  gap <- difference_ci(subset(survey_design(data), !is.na(group)), "group", outcome)

  data  <- data[!is.na(group), ]
  g1    <- data$group
  y     <- data[[outcome]]
  w     <- data$weight
  n     <- min(sum(g1), sum(!g1))                      # number of matched pairs
  X     <- model.matrix(reformulate(vars), data)
  term  <- attr(X, "assign")                           # variable of each column
  codes <- lapply(data[vars], as.integer)
  if (coef_from == "both") X <- cbind(X, group = as.numeric(g1))
  in_model <- switch(coef_from, both = rep(TRUE, length(y)), group1 = g1, group0 = !g1)
  beta_all <- fit_logit(X[in_model, ], y[in_model], w[in_model])

  # Constant and linear predictor of each variable for the children in `rows`
  constant <- function(beta) {
    beta[[1]] + if (coef_from == "both") 0.5 * beta[["group"]] else 0
  }
  parts <- function(beta, rows) {
    sapply(seq_along(vars), function(k) c(0, beta[which(term == k)])[codes[[k]][rows]])
  }

  # Estimates: in every repetition n children are drawn from each group (with
  # probability proportional to the weight), ranked, matched and compared
  Z  <- parts(beta_all, seq_along(y))
  a  <- constant(beta_all)
  r1 <- which(g1)
  r0 <- which(!g1)
  draws <- future_sapply(seq_len(n_reps), function(r) {
    i1 <- sample(r1, n, replace = TRUE, prob = w[r1])
    i0 <- sample(r0, n, replace = TRUE, prob = w[r0])
    order <- sample.int(length(vars))
    i1 <- i1[order(rowSums(Z[i1, ]))]
    i0 <- i0[order(rowSums(Z[i0, ]))]
    contributions(a, Z[i1, ], Z[i0, ], order)
  }, future.seed = seed)
  estimate  <- 100 * rowMeans(draws)
  explained <- sum(estimate)

  # Confidence intervals: cluster bootstrap of the whole analysis. The model is fitted
  # again in every replicate. The groups are matched at n equal steps of their weighted
  # distributions, so that the interval does not contain the noise of the random draws
  equal_steps <- function(rows, eta, w) {
    o <- order(eta)
    share <- cumsum(w[o]) / sum(w)
    rows[o[pmin(findInterval((seq_len(n) - 0.5) / n, share) + 1, length(o))]]
  }
  boot <- future_sapply(seq_len(n_boot), function(b) {
    wb   <- bootstrap_weights(w, data$psu, data$stratum, n_clusters)
    fit  <- which(wb > 0 & in_model)
    beta <- fit_logit(X[fit, ], y[fit], wb[fit], beta_all)
    rows <- which(wb > 0)                                    # children in this replicate
    g    <- g1[rows]
    v    <- wb[rows]
    Z    <- parts(beta, rows)
    eta  <- constant(beta) + rowSums(Z)
    p    <- plogis(eta)
    diff <- weighted.mean(y[rows][g], v[g]) - weighted.mean(y[rows][!g], v[!g])
    expl <- weighted.mean(p[g], v[g]) - weighted.mean(p[!g], v[!g])
    i1   <- equal_steps(which(g), eta[g], v[g])
    i0   <- equal_steps(which(!g), eta[!g], v[!g])
    con  <- replicate(n_orders, contributions(constant(beta), Z[i1, ], Z[i0, ],
                                              sample.int(length(vars))))
    c(expl, diff - expl, rowMeans(con))
  }, future.seed = seed)
  ci <- 100 * apply(boot, 1, quantile, probs = c(0.025, 0.975))

  data.frame(
    component = c("difference", "explained", "unexplained", vars),
    est  = c(gap$diff, explained, gap$diff - explained, estimate),
    low  = c(gap$low, ci[1, ]), high = c(gap$high, ci[2, ])) |>
    mutate(share = 100 * est / gap$diff)
}

# ---- 2. Difference between Nepal and Bangladesh -----------------------------------------------

in_sample <- function(keep, group = both$nepal) ifelse(keep, group, NA)
main <- in_sample(both$in_main)

cross <- list(
  "Pooled coefficients"        = fairlie(both, main, common_vars),
  "Coefficients of Bangladesh" = fairlie(both, main, common_vars, coef_from = "group0"),
  "Coefficients of Nepal"      = fairlie(both, main, common_vars, coef_from = "group1"))

tableS2 <- data.frame(component = cross[[1]]$component)
tableS2$label <- c("Difference between the countries", "Explained part", "Unexplained part",
                   var_labels[common_vars])
for (name in names(cross)) {
  tableS2[[name]] <- with(cross[[name]], fmt_ci(est, low, high, to = " to "))
}
print_table(tableS2, "Table S2. Contribution of each characteristic to the difference, points (95% CI)")
save_table(tableS2, "tableS2")

# Fig. 2: contribution of each variable, main analysis. Size, font, colour and file
# formats are set in config/config.yml
fig <- config$figure
line_width <- function(pt) pt * 25.4 / 72.27 * 96 / 72.27        # points to ggplot units
axis_line  <- element_line(colour = "black", linewidth = line_width(fig$axis_line_pt))
short_labels <- var_labels
short_labels[c("internet_use", "area", "comm_educ")] <-
  c("Internet use", "Residence", "Community education")
short_labels <- gsub("'", "\u2019", short_labels)

fig2 <- filter(cross[[1]], component %in% common_vars) |>
  mutate(label = reorder(short_labels[component], est))
plot <- ggplot(fig2, aes(est, label)) +
  geom_col(fill = fig$bar_colour, width = 0.65) +
  geom_errorbar(aes(xmin = low, xmax = high), width = 0.3, orientation = "y",
                linewidth = line_width(fig$interval_line_pt)) +
  geom_vline(xintercept = 0, linewidth = line_width(fig$axis_line_pt)) +
  scale_x_continuous(labels = function(x) sub("-", "\u2212", x)) +
  labs(x = "Contribution to the Nepal \u2212 Bangladesh difference (percentage points)", y = NULL) +
  theme_classic(base_size = fig$title_pt, base_family = fig$font) +
  theme(axis.text = element_text(size = fig$text_pt, colour = "black"),
        axis.title = element_text(size = fig$title_pt),
        axis.line.x = axis_line, axis.ticks.x = axis_line, axis.ticks.length = unit(2, "pt"),
        axis.line.y = element_blank(), axis.ticks.y = element_blank(),
        panel.grid.major.x = element_line(colour = "grey88",
                                          linewidth = line_width(fig$axis_line_pt)),
        plot.margin = margin(1.5, 1.5, 1.5, 1.5, "mm"))
save_figure <- function(format, ...) {
  ggsave(file.path(folders$figures, paste0("figure2.", format)), plot, width = fig$width_mm,
         height = fig$height_mm, units = "mm", ...)
}
for (format in fig$formats) {
  if (format == "pdf") {
    save_figure(format, device = cairo_pdf)                 # cairo embeds the font in the pdf
  } else {
    save_figure(format, dpi = fig$dpi, type = "cairo")
  }
}

# ---- 3. Sensitivity analyses --------------------------------------------------------------------

no_residence <- setdiff(common_vars, "area")
common_index <- c(setdiff(common_vars, c("wealth", "comm_poverty")),
                  "wealth_common", "comm_poverty_common")
same_weight  <- both |>                                  # same total weight for each country
  group_by(country) |>
  mutate(weight = weight * nrow(both) / 2 / sum(weight)) |>
  ungroup()

# Reweighting (DiNardo, Fortin and Lemieux 1996) needs no model of registration. A
# logistic model predicts the country from the characteristics. With the odds of being
# in the other country as an extra weight, the children of one country get the
# characteristics of the other; the change in their coverage is the explained part.
reweighting <- function(data, vars) {
  n_clusters <- tapply(data$psu, data$stratum, n_distinct)
  data <- filter(data, in_main)
  X <- model.matrix(reformulate(vars), data)
  y <- data$registered
  nepal <- data$nepal
  explained <- function(w, beta = rep(0, ncol(X))) {
    w[nepal]  <- w[nepal] / sum(w[nepal])                # same weight for each country
    w[!nepal] <- w[!nepal] / sum(w[!nepal])
    use  <- w > 0
    beta <- fit_logit(X[use, ], as.numeric(nepal[use]), w[use] * length(w), beta)
    odds <- exp(drop(X %*% beta))
    coverage <- function(who, extra) weighted.mean(y[who], w[who] * extra[who])
    one  <- rep(1, length(w))
    list(beta = beta, est = 100 * c(
      bangladesh = coverage(!nepal, odds) - coverage(!nepal, one),
      nepal      = coverage(nepal, one) - coverage(nepal, 1 / odds)))
  }
  all  <- explained(data$weight)
  boot <- future_sapply(seq_len(n_boot), function(b) {
    explained(bootstrap_weights(data$weight, data$psu, data$stratum, n_clusters), all$beta)$est
  }, future.seed = seed)
  ci <- apply(boot, 1, quantile, probs = c(0.025, 0.975))
  data.frame(est = all$est, low = ci[1, ], high = ci[2, ],
             share = 100 * all$est / cross[[1]]$est[1])
}

sensitivity <- list(
  "Birth certificate as the outcome" = fairlie(both, main, common_vars, "certificate"),
  "Common wealth index" = fairlie(both, main, common_index),
  "Larger sample, without birth order and internet use" =
    fairlie(both, in_sample(both$in_full), setdiff(common_vars, c("birth_order", "internet_use"))),
  "Without place of residence, pooled coefficients" = fairlie(both, main, no_residence),
  "Without place of residence, coefficients of Bangladesh" =
    fairlie(both, main, no_residence, coef_from = "group0"),
  "Without place of residence, coefficients of Nepal" =
    fairlie(both, main, no_residence, coef_from = "group1"),
  "Same total weight for each country" = fairlie(same_weight, main, common_vars))
rw1 <- reweighting(both, common_vars)
rw2 <- reweighting(both, no_residence)
reweighted <- list(
  "Children of Bangladesh given the characteristics of Nepal" = rw1["bangladesh", ],
  "Children of Nepal given the characteristics of Bangladesh" = rw1["nepal", ],
  "Children of Bangladesh, without place of residence"        = rw2["bangladesh", ],
  "Children of Nepal, without place of residence"             = rw2["nepal", ])

explained <- lapply(c(cross, sensitivity), filter, component == "explained")
table4 <- bind_rows(c(explained, reweighted), .id = "analysis") |>
  transmute(analysis, "Explained part, points (95% CI)" = fmt_ci(est, low, high, to = " to "),
            "% of difference" = num(share, 1))
table4$"Difference, points" <- num(c(
  sapply(c(cross, sensitivity), function(x) x$est[1]), rep(cross[[1]]$est[1], 4)), 2)
print_table(table4, "Table 4. Explained part of the difference between Nepal and Bangladesh")
save_table(table4, "table4")

# ---- 4. Differences within each country (Table S3) ---------------------------------------------------

# Group 1 and group 0, and the variables that are left out of the model
within <- list(
  "richest 40% - poorest 40%" = list(
    group = function(d) case_when(d$wealth %in% c("Fourth", "Richest") ~ TRUE,
                                  d$wealth %in% c("Poorest", "Second") ~ FALSE),
    left_out = c("wealth", "comm_poverty")),
  "urban - rural" = list(group = function(d) d$area == "Urban", left_out = "area"))

tableS3 <- bind_rows(lapply(names(children), function(country) {
  bind_rows(lapply(names(within), function(name) {
    d <- children[[country]]
    d$group <- in_sample(d$in_main, within[[name]]$group(d))
    x <- difference_ci(subset(survey_design(d), !is.na(group)), "group")
    row <- data.frame(difference = paste0(country, ": ", name),
                      first = num(x$first, 2), second = num(x$second, 2),
                      points = fmt_ci(x$diff, x$low, x$high, to = " to "),
                      explained = "", share = "")
    if (abs(x$diff) >= 2) {         # smaller differences are not decomposed
      e <- fairlie(d, d$group, setdiff(model_vars, within[[name]]$left_out))[2, ]
      row$explained <- fmt_ci(e$est, e$low, e$high, to = " to ")
      row$share <- num(e$share, 1)
    }
    row
  }))
}))
names(tableS3) <- c("Difference", "First group, %", "Second group, %",
                    "Difference, points (95% CI)", "Explained part, points (95% CI)",
                    "% of difference")
print_table(tableS3, "Table S3. Wealth and urban-rural differences within each country")
save_table(tableS3, "tableS3")
plan(sequential)
