################################################################################
# Project: Suicide rates by sex and district in Greenland, 1983-2023
# Author: Anonymized for peer review
# Last updated: 04.12.26
################################################################################

# Setup
rm(list = ls())
library(brms)
library(ggplot2)

# Set working drive here!!!
setwd()
set.seed(82)

# Reading StatBank files, where "-" means zero
rd <- function(f, nm) {
  d <- read.csv(f, fileEncoding = "latin1", na.strings = "-", col.names = nm)
  d[is.na(d)] <- 0
  d
}

# Loading raw data sets
d_old <- rd("BEXLD1_20261022-190132.csv",   # Suicide, 1983-2010
            c("year", "district", "cause", "sex", "age", "n"))
d_new <- rd("SUXLDA1A_20261022-190231.csv", # Suicide, 2002-2023
            c("age", "cause", "district", "sex", "year", "n"))   
d_pop <- rd("BEXSTC_20261022-190009.csv",   # Population by district, sex, age
            c("age", "district", "sex", "year", "pop"))           

# Ivittuut: suicides in each table, and population from 2018
print(c(old = sum(d_old$n[d_old$district == "Ivittuut"]),
        new = sum(d_new$n[d_new$district == "Ivittuut"])))
iv <- subset(d_pop, district == "Ivittuut" & sex != "Total")
print(tapply(iv$pop, iv$year, sum)[as.character(2018:2023)])

# District labels (Ivittuut excluded)
districts <- c("Nanortalik", "Qaqortoq", "Narsaq", "Paamiut", "Nuuk",
               "Maniitsoq", "Sisimiut", "Kangaatsiaq", "Aasiaat",
               "Qasigiannguit", "Ilulissat", "Qeqertarsuaq", "Uummannaq",
               "Upernavik", "Qaanaaq", "Tasiilaq", "Ittoqqortoormiit")

# Districts in East Greenland
east <- c("Tasiilaq", "Ittoqqortoormiit")

# Defining the age breaks and labels
age_breaks <- c(-1, 14, 19, 24, 29, 34, 39, 44, 49, 54, 59, Inf)
age_labels <- c("0-14", "15-19", "20-24", "25-29", "30-34", "35-39",
                "40-44", "45-49", "50-54", "55-59", "60+")

# Posterior median and 90% credible interval
qs <- function(x) setNames(round(quantile(x, c(0.5, 0.05, 0.95)), 2), 
                           c("median", "lo90", "hi90"))

# Old table uses former names for Qaanaaq and Ittoqqortoormiit
d_old$district <- sub("Avanersuaq", "Qaanaaq", 
                      sub("Illoqqortoormiut", "Ittoqqortoormiit", 
                          d_old$district))
# New table codes sex as Man/Woman; recoded to Men/Women as in the old table
d_new$sex <- ifelse(d_new$sex == "Man", "Men", "Women")

# Stacking both tables with a source label
d <- rbind(cbind(d_old[c("year", "district", "sex", "age", "n")], src = "old"),
           cbind(d_new[c("year", "district", "sex", "age", "n")], src = "new"))
d <- subset(d, district %in% districts)
d$agegrp <- cut(d$age, age_breaks, labels = age_labels)

# Overlap 2002-2010: totals by sex and % of district-years that agree exactly
ov <- subset(d, year %in% 2002:2010)
print(xtabs(n ~ sex + src, ov))
dyx <- xtabs(n ~ year + district + src, ov)
print(round(100 * mean(dyx[, , "new"] == dyx[, , "old"]), 1))

# District-years where the two tables disagree
dis <- which(dyx[, , "new"] != dyx[, , "old"], arr.ind = TRUE)
print(data.frame(year = rownames(dyx)[dis[, 1]], 
                 district = colnames(dyx)[dis[, 2]],
                 old = dyx[, , "old"][dis], new = dyx[, , "new"][dis]))

# Share agreeing within one suicide
print(round(100 * mean(abs(dyx[, , "new"] - dyx[, , "old"]) <= 1), 1))

# Agreement by sex, with and without district-years where both tables record zero
dysx <- xtabs(n ~ year + district + sex + src, ov)
for (s in c("Women", "Men")) {
  o <- dysx[, , s, "old"]; n <- dysx[, , s, "new"]
  nz <- o > 0 | n > 0
  print(c(sex = s, agree_all = round(100 * mean(o == n), 1),
          agree_nonzero = round(100 * mean((o == n)[nz]), 1), n_nonzero = sum(nz)))
}

# Both sexes together: exact agreement, nonzero counts, and differences of one
o <- dysx[, , , "old"]; n <- dysx[, , , "new"]; nz <- o > 0 | n > 0
print(c(agree_all = round(100 * mean(o == n), 1), n_nonzero = sum(nz),
        agree_nonzero = sum((o == n)[nz]), differ = sum(o != n),
        differ_by_one = sum(abs(o - n) == 1)))

# District-years where the two tables disagree, by sex
dis_s <- which(dysx[, , , "new"] != dysx[, , , "old"], arr.ind = TRUE)
print(data.frame(year = dimnames(dysx)$year[dis_s[, 1]],
                 district = dimnames(dysx)$district[dis_s[, 2]],
                 sex = dimnames(dysx)$sex[dis_s[, 3]],
                 old = dysx[, , , "old"][dis_s], new = dysx[, , , "new"][dis_s]))

# Keeping both tables for the changeover sensitivity check
d_all <- d
# Old table to 2001, new table from 2002
d <- subset(d, (src == "old" & year <= 2001) | (src == "new" & year >= 2002))

# Mid-year population by district, sex and age group
pop <- subset(d_pop, district %in% districts & sex != "Total")
pop$agegrp <- cut(pop$age, age_breaks, labels = age_labels)
pop <- aggregate(pop ~ year + district + sex + agegrp, pop, sum)
# Matching each cell to the same cell one year later
key <- function(yr) paste(pop$district, pop$sex, pop$agegrp, yr)
pop$py <- (pop$pop + pop$pop[match(key(pop$year + 1), key(pop$year))]) / 2

# Deaths and population by district, sex, age group and year
panel <- merge(subset(pop, year %in% 1983:2023),
               aggregate(n ~ year + district + sex + agegrp, d, sum), 
               all.x = TRUE)
panel$n[is.na(panel$n)] <- 0
panel$east <- panel$district %in% east

# National rates by sex and age, 1983-2023, and expected deaths
std <- aggregate(cbind(n, py) ~ sex + agegrp, panel, sum)
std$rate <- std$n / std$py
print(transform(std, py = round(py), rate = round(1e5 * rate, 1)))
panel$E <- panel$py * std$rate[match(paste(panel$sex, panel$agegrp), 
                                     paste(std$sex, std$agegrp))]
crude <- tapply(std$n, std$sex, sum) / tapply(std$py, std$sex, sum)
print(round(1e5 * crude, 1))

# East Greenland ratio under direct and indirect standardization
std$w <- std$py / ave(std$py, std$sex, FUN = sum)
panel$period <- cut(panel$year, c(1982, 1996, 2010, 2023),
                    labels = c("1983-1996", "1997-2010", "2011-2023"))
a <- aggregate(cbind(n, py, E) ~ sex + period + east + agegrp, panel, sum)
a$dsr <- a$n / a$py * std$w[match(paste(a$sex, a$agegrp), 
                                  paste(std$sex, std$agegrp))]
a <- aggregate(cbind(dsr, n, E) ~ sex + period + east, a, sum)
a <- merge(subset(a, east), subset(a, !east), by = c("sex", "period"))
print(data.frame(a[c("sex", "period")], direct = round(a$dsr.x / a$dsr.y, 2),
                 indirect = round((a$n.x / a$E.x) / (a$n.y / a$E.y), 2)))

# Observed and expected suicides by district, sex and year
dy <- aggregate(cbind(O = n, E) ~ district + sex + year, panel, sum)
dy$t <- (dy$year - 2003) / 10
dy$district <- factor(dy$district, levels = districts)
print(tapply(dy$O, dy$sex, sum))

# Average number of districts per year with no suicides
print(tapply(dy$O == 0, dy$sex, mean) * length(districts))

# Three largest districts by person-years, 1983-2023
print(head(sort(tapply(panel$py, panel$district, sum), decreasing = TRUE), 3))

################################################################################
# Model formulas: linear and smooth district trends
################################################################################

# Defining models
f_lin <- bf(O ~ t + (1 + t | district) + offset(log(E)))
f_k5 <- bf(O ~ s(t, k = 5) + s(t, district, bs = "fs", k = 5) + offset(log(E)))
f_k8 <- bf(O ~ s(t, k = 8) + s(t, district, bs = "fs", k = 8) + offset(log(E)))

# Specifying priors
pri_lin <- c(prior(normal(0, 1), class = Intercept),
             prior(normal(0, 1), class = b),
             prior(normal(0, 0.5), class = sd),
             prior(lkj(2), class = cor))
pri_gam <- c(prior(normal(0, 1), class = Intercept),
             prior(normal(0, 1), class = b),
             prior(normal(0, 1), class = sds))
pri_nb <- c(pri_gam, prior(gamma(2, 0.1), class = shape)) 

# Fitting the models
fit <- function(f, s, family, prior) {
  brm(f, data = subset(dy, sex == s), family = family, prior = prior,
      chains = 4, iter = 4000, warmup = 2000, cores = 4, seed = 2026, init = 0,
      control = list(adapt_delta = 0.99, max_treedepth = 12),
      backend = "cmdstanr", refresh = 0)
}

fits <- list(women_lin = fit(f_lin, "Women", poisson(),     pri_lin),
             men_lin   = fit(f_lin, "Men",   poisson(),     pri_lin),
             women_k5  = fit(f_k5,  "Women", poisson(),     pri_gam),
             men_k5    = fit(f_k5,  "Men",   poisson(),     pri_gam),
             women_k8  = fit(f_k8,  "Women", poisson(),     pri_gam),
             men_k8    = fit(f_k8,  "Men",   poisson(),     pri_gam),
             women_nb  = fit(f_k5,  "Women", negbinomial(), pri_nb),
             men_nb    = fit(f_k5,  "Men",   negbinomial(), pri_nb))

################################################################################
# Results
################################################################################

# Convergence diagnostics
print(t(sapply(fits, function(m) c(
  max_rhat = round(max(rhat(m), na.rm = TRUE), 3),
  min_ess_ratio = round(min(neff_ratio(m), na.rm = TRUE), 2),
  divergent = sum(subset(nuts_params(m), Parameter == "divergent__")$Value)))))

# Fitted rates per 100,000 in each year
rates <- function(m, s) {
  nd <- expand.grid(district = factor(districts, levels = districts), 
                    year = 1983:2023, E = 1)
  nd$t <- (nd$year - 2003) / 10
  r <- posterior_epred(m, newdata = nd) * 1e5 * crude[[s]]
  colnames(r) <- nd$district
  lapply(split(seq_len(ncol(r)), nd$year), function(j) r[, j])
}

# Stacking weights and stacked posterior
R <- list(); R_models <- list(); I <- list()
for (s in c("Women", "Men")) {
  v <- paste0(tolower(s), c("_lin", "_k5", "_k8"))
  l <- lapply(fits[v], loo)
  w <- loo_model_weights(l, method = "stacking")
  print(loo_compare(l))
  print(round(w, 2))
  print(sapply(l, function(x) max(loo::pareto_k_values(x))))
  R_models[[s]] <- lapply(fits[v], rates, s = s)
  n <- ndraws(fits[[v[1]]])
  # Draws from each model in proportion to its weight, same draws for all years
  nj <- round(as.numeric(w) * n)
  nj[which.max(nj)] <- nj[which.max(nj)] + n - sum(nj)
  I[[s]] <- lapply(nj, function(k) sample(n, k))
  R[[s]] <- sapply(as.character(1983:2023), function(y)
    do.call(rbind, Map(function(r, i) r[[y]][i, , drop = FALSE], 
                       R_models[[s]], I[[s]])), simplify = FALSE)
}

# Summary measures, giving equal weight to each district
contrasts <- function(R) {
  ch <- log(R[["2023"]] / R[["1983"]])
  ie <- districts %in% east
  x <- list(change_typical = exp(rowMeans(ch)),
            change_typical_outside_east = exp(rowMeans(ch[, !ie])),
            east_level_2003 = exp(rowMeans(log(R[["2003"]][, ie])) -
                                    rowMeans(log(R[["2003"]][, !ie]))),
            east_change_ratio = exp(rowMeans(ch[, ie]) - rowMeans(ch[, !ie])))
  cbind(t(sapply(x, qs)), 
        pr_gt_1 = round(sapply(x, function(v) mean(v > 1)), 2))
}

for (s in c("Women", "Men")) print(contrasts(R[[s]]))

# District estimates (Table 1)
est <- do.call(rbind, lapply(c("Women", "Men"), function(s) {
  i <- dy$sex == s
  obs <- tapply(dy$O[i], dy$district[i], sum)
  ex <- tapply(dy$E[i], dy$district[i], sum)
  data.frame(sex = s, district = districts, obs = c(obs), exp = round(c(ex), 1),
             rate = round(c(1e5 * crude[[s]] * obs / ex)),
             smr = c(obs / ex),  # unrounded, used only for ordering
             r1983 = t(apply(R[[s]][["1983"]], 2, qs)),
             r2023 = t(apply(R[[s]][["2023"]], 2, qs)),
             change = t(apply(R[[s]][["2023"]] / R[[s]][["1983"]], 2, qs)),
             pr_up = round(colMeans(R[[s]][["2023"]] > R[[s]][["1983"]]), 2), 
             row.names = NULL)
}))

print(est[order(est$sex != "Women", -est$smr), names(est) != "smr"])

# Unrounded probability of a female increase in Sisimiut (Table 1 footnote)
print(round(mean(R$Women[["2023"]][, "Sisimiut"] > R$Women[["1983"]][, "Sisimiut"]), 3))

# Monte Carlo standard error of this probability under the linear model (85% of the weight),
# with draws arranged by chain (4 chains of 2,000 post-warm-up draws)
up <- as.numeric(R_models$Women$women_lin[["2023"]][, "Sisimiut"] >
                   R_models$Women$women_lin[["1983"]][, "Sisimiut"])
print(round(c(pr = mean(up), mcse = posterior::mcse_mean(matrix(up, ncol = 4)),
              ess = posterior::ess_mean(matrix(up, ncol = 4))), 3))

# Share of expected female suicides by district
i <- dy$sex == "Women"
print(round(prop.table(tapply(dy$E[i], dy$district[i], sum)), 2))

# Directly age-standardized rates by district, 1983-2023
dd <- aggregate(cbind(n, py) ~ sex + district + agegrp, panel, sum)
dd$dsr <- 1e5 * dd$n / dd$py * std$w[match(paste(dd$sex, dd$agegrp),
                                           paste(std$sex, std$agegrp))]
dm <- merge(aggregate(dsr ~ sex + district, dd, sum),
            aggregate(cbind(O, E) ~ sex + district, dy, sum))
dm$isr <- 1e5 * crude[dm$sex] * dm$O / dm$E
print(transform(dm, dsr = round(dsr, 1), isr = round(isr, 1)))
# Range of direct relative to indirect rates, and districts above the national rate
print(round(range(dm$dsr / dm$isr), 3))
print(with(dm, table(sex, direct_above = dsr > 1e5 * crude[sex],
                     indirect_above = isr > 1e5 * crude[sex])))

# Suicides and indirectly age-standardized rates by district, 2014-2023
rec <- aggregate(cbind(O, E) ~ sex + district, subset(dy, year >= 2014), sum)
print(transform(rec, rate = round(1e5 * crude[sex] * O / E)))

# Totals for Greenland, the seven priority districts, and Nuuk and Ilulissat
pri <- c(east, "Qaanaaq", "Upernavik", "Nanortalik", "Narsaq", "Qaqortoq")
grp <- list(greenland = districts, priority = pri, nuuk_ilulissat = c("Nuuk", "Ilulissat"))
for (s in c("Women", "Men")) {
  r <- subset(rec, sex == s)
  print(sapply(grp, function(g) c(O = sum(r$O[r$district %in% g]),
                                  rate = round(1e5 * crude[[s]] * sum(r$O[r$district %in% g]) / sum(r$E[r$district %in% g])))))
}

# National change, weighting districts by expected suicides
nat <- function(s, y) {
  i <- dy$sex == s & dy$year == y
  w <- tapply(dy$E[i], dy$district[i], sum)
  drop(R[[s]][[as.character(y)]] %*% w) / sum(w)
}

for (s in c("Women", "Men")) {
  ch <- nat(s, 2023) / nat(s, 1983)
  print(c(qs(ch), pr_up = round(mean(ch > 1), 2)))
}

# Probability that the female-to-male ratio rose
print(round(sapply(districts, function(d)
  mean(R$Women[["2023"]][, d] / R$Men[["2023"]][, d] >
         R$Women[["1983"]][, d] / R$Men[["1983"]][, d])), 2))
# Unrounded for the two districts at 0.80
print(round(sapply(c("Upernavik", "Qaanaaq"), function(d)
  mean(R$Women[["2023"]][, d] / R$Men[["2023"]][, d] >
         R$Women[["1983"]][, d] / R$Men[["1983"]][, d])), 3))

# National female-to-male ratio in 1983 and 2023, and its change
fm <- sapply(c(1983, 2023), function(y) nat("Women", y) / nat("Men", y))
print(apply(cbind(fm, fm[, 2] / fm[, 1]), 2, qs))
print(round(mean(fm[, 2] > fm[, 1]), 2))

# Share of that change due to falling male rates in Nuuk and Ilulissat:
# national male rate in 2023 with these two districts held at their 1983 rates
i <- dy$sex == "Men" & dy$year == 2023
w <- tapply(dy$E[i], dy$district[i], sum)
cf <- R$Men[["2023"]]
cf[, c("Nuuk", "Ilulissat")] <- R$Men[["1983"]][, c("Nuuk", "Ilulissat")]
fm_cf <- nat("Women", 2023) / (drop(cf %*% w) / sum(w))
print(qs(1 - log(fm_cf / fm[, 1]) / log(fm[, 2] / fm[, 1])))

# Probability that Tasiilaq has the highest female rate in 2023
print(mean(districts[max.col(R$Women[["2023"]])] == "Tasiilaq"))

# Sensitivity to the choice of model
for (s in c("Women", "Men")) {
  ml <- c(R_models[[s]], nb = list(rates(fits[[paste0(tolower(s), "_nb")]], s)))
  print(lapply(ml, contrasts))
  print(round(sapply(ml, function(r) colMeans(r[["2023"]] > r[["1983"]])), 2))
  # Lowest probability across models among districts with Pr > 0.8 in the stacked model
  up <- colMeans(R[[s]][["2023"]] > R[[s]][["1983"]]) > 0.8
  if (any(up)) print(round(min(sapply(ml, function(r)
    colMeans(r[["2023"]] > r[["1983"]]))[up, ]), 3))
}
# Unrounded for the two districts at 0.80 under the linear model for women
print(round(colMeans(R_models$Women$women_lin[["2023"]] >
                       R_models$Women$women_lin[["1983"]])[c("Paamiut", "Sisimiut")], 3))

# Posterior predictive check 
stat <- list(zero_share = function(y) mean(y == 0), max_count = max)
for (s in c("Women", "Men")) {
  v <- paste0(tolower(s), c("_lin", "_k5", "_k8"))
  Y <- do.call(rbind, Map(function(m, i) posterior_predict(m)[i, , drop = FALSE], 
                          fits[v], I[[s]]))
  o <- dy$O[dy$sex == s]
  print(cbind(observed = sapply(stat, function(f) round(f(o), 2)),
              t(sapply(stat, function(f) qs(apply(Y, 1, f))))))
  print(subset(dy, sex == s)[which.max(o), c("district", "year", "O")])
}

# Average fitted rates in 1983-1992 and 2014-2023 instead of single years
ie <- districts %in% east
for (s in c("Women", "Men")) {
  Rp <- list("1983" = Reduce(`+`, R[[s]][as.character(1983:1992)]) / 10,
             "2003" = R[[s]][["2003"]],
             "2023" = Reduce(`+`, R[[s]][as.character(2014:2023)]) / 10)
  print(contrasts(Rp))
  ch <- rowMeans(sapply(2014:2023, nat, s = s)) / rowMeans(sapply(1983:1992, nat, s = s))
  print(c(qs(ch), pr_up = round(mean(ch > 1), 2)))
  print(round(colMeans(Rp[["2023"]] > Rp[["1983"]]), 2))
  print(round(mean(Rp[["2023"]][, "Sisimiut"] > Rp[["1983"]][, "Sisimiut"]), 3))
  # East Greenland level in other years and periods
  print(sapply(list(y1983 = R[[s]][["1983"]], y2023 = R[[s]][["2023"]],
                    early = Rp[["1983"]], late = Rp[["2023"]]),
               function(x) qs(exp(rowMeans(log(x[, ie])) - rowMeans(log(x[, !ie]))))))
}

# Changeover moved to 2011: counts, national rates and expected suicides rebuilt
pa <- merge(subset(pop, year %in% 1983:2023),
            aggregate(n ~ year + district + sex + agegrp,
                      subset(d_all, (src == "old" & year <= 2010) |
                               (src == "new" & year >= 2011)), sum), all.x = TRUE)
pa$n[is.na(pa$n)] <- 0
sa <- aggregate(cbind(n, py) ~ sex + agegrp, pa, sum)
pa$E <- pa$py * (sa$n / sa$py)[match(paste(pa$sex, pa$agegrp), paste(sa$sex, sa$agegrp))]
dy_alt <- aggregate(cbind(O = n, E) ~ district + sex + year, pa, sum)
dy_alt$t <- (dy_alt$year - 2003) / 10
dy_alt$district <- factor(dy_alt$district, levels = districts)

# Refits with the changeover moved to 2011 and without Nuuk 1984 (men)
alt <- list(changeover_2011 = dy_alt,
            no_nuuk_1984 = subset(dy, !(district == "Nuuk" & year == 1984)))
for (a in names(alt)) for (s in c("Women", "Men")) {
  if (a == "no_nuuk_1984" && s == "Women") next
  v <- paste0(tolower(s), c("_lin", "_k5", "_k8"))
  fl <- lapply(fits[v], update, newdata = subset(alt[[a]], sex == s),
               seed = 2026, cores = 4, refresh = 0)
  w <- loo_model_weights(lapply(fl, loo), method = "stacking")
  rl <- lapply(fl, rates, s = s)
  nj <- round(as.numeric(w) * n)
  nj[which.max(nj)] <- nj[which.max(nj)] + n - sum(nj)
  i <- lapply(nj, function(k) sample(n, k))
  Ra <- sapply(c("1983", "2003", "2023"), function(y)
    do.call(rbind, Map(function(r, j) r[[y]][j, , drop = FALSE], rl, i)), simplify = FALSE)
  print(c(a, s))
  print(round(w, 2))
  print(contrasts(Ra))
  print(round(rbind(change = apply(Ra[["2023"]] / Ra[["1983"]], 2, median),
                    pr_up = colMeans(Ra[["2023"]] > Ra[["1983"]])), 2))
}

# Figures 1 and R1: fitted rates with 90% credible intervals
fig <- do.call(rbind, lapply(c("Women", "Men"), function(s)
  do.call(rbind, lapply(1983:2023, function(y) {
    q <- apply(R[[s]][[as.character(y)]], 2, quantile, c(0.05, 0.5, 0.95))
    data.frame(sex = s, year = y, district = districts, lo = q[1, ], med = q[2, ], hi = q[3, ])
  }))))
fig$district <- factor(fig$district, levels = c(east, setdiff(
  districts[order(-est$smr[est$sex == "Women"])], east)))
p <- ggplot(fig, aes(year, med, colour = sex, fill = sex)) +
  geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.2, colour = NA) +
  geom_line() + facet_wrap(~ district, ncol = 4, scales = "free_y") + scale_y_log10() +
  labs(x = NULL, y = "Suicides per 100,000 (log scale)", colour = NULL, fill = NULL) +
  theme_bw(base_size = 9) + theme(legend.position = "bottom")
ggsave("figureR1.pdf", p, width = 7, height = 8.5)

# Districts discussed in the text: the seven priority districts, Ilulissat and Nuuk
sel <- c(pri, "Ilulissat", "Nuuk")
ggsave("figure1.pdf", width = 7, height = 6.5,
       p + subset(fig, district %in% sel) +
         facet_wrap(~ district, ncol = 3, scales = "free_y"))

################################################################################
# Session info
################################################################################

sessionInfo() 
cmdstanr::cmdstan_version()