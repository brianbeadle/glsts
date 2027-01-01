# Sex-specific suicide trends in Greenland's small districts, 1983–2023

Replication material for the Short Communication "Sex-specific suicide trends in Greenland's small districts, 1983–2023", submitted to *Mental Health & Prevention*. This document describes the data, the model specification, and the additional results to which the article refers as "see repository".

## Contents

| File | Description |
| --- | --- |
| `01-script.R` | Reproduces all results in the article and in this document, and saves the figures |
| `BEXLD1_20261022-190132.csv` | Suicide deaths by year, district, sex, and single year of age, 1983–2010. Statistics Greenland, archived table BEELD1 (file name BEXLD1), cause "E48 Suicide" |
| `SUXLDA1A_20261022-190231.csv` | Deaths with underlying cause "Suicide and attempted suicide" by year, district, sex, and single year of age, 2002–2023. Statistics Greenland, table SUELDA1A (file name SUXLDA1A). The category contains deaths only |
| `BEXSTC_20261022-190009.csv` | Population on 1 January by district, sex, and single year of age, 1977–2026. Statistics Greenland, table BEESTC (file name BEXSTC) |
| `figure1.pdf` | Figure 1 of the article |
| `figureR1.pdf` | Fitted rates in all 17 districts (Figure R1) |

## Reproducing the results

Set the working directory at the top of `01-script.R` to the folder containing the three data files and run the script. It prints all results to the console and saves `figure1.pdf` and `figureR1.pdf`. Fitting the models takes a few minutes on four cores.

Results were produced with ```R``` 4.5.1, ```brms``` 2.23.0, ```cmdstanr``` 0.8.0, ```CmdStan``` 2.38.0, ```loo``` 2.10.1, ```posterior``` 1.7.0, ```mgcv``` 1.9-3, and ```ggplot2``` 4.0.3 on Windows 11. The script ends by printing `sessionInfo()`.

*Note: Rerunning the models on another machine or ```CmdStan``` version gives slightly different posterior summaries, typically in the second decimal, without changing the conclusions.* 

## Guide to the article

| Article section | Content | Location |
| --- | --- | --- |
| 2.1 Data | Agreement of the two death tables; assignment by residence | Data; Table R1 |
| 2.1 Data | Changeover moved from 2002 to 2011 | Table R2 |
| 2.2 Statistical analysis | Expected suicides and national rates | Methods; Table R3 |
| 2.2 Statistical analysis | Direct standardization | Table R4 |
| 2.2 Statistical analysis | Model specification, priors, and convergence | Methods; Table R5 |
| 2.2 Statistical analysis | Stacking weights | Methods; Table R6 |
| 2.2 Statistical analysis | Evidence rule | Methods |
| 3 Results; Table 1 | Summary measures and district estimates | Tables R7 and R8 |
| 3 Results; 4 Discussion | Female-to-male ratio and the contribution of Nuuk and Ilulissat | Table R9 |
| 3 Results | Results under each candidate model and the negative binomial model | Tables R10 and R11 |
| 3 Results | Posterior predictive check | Table R12 |
| 3 Results | Period averages; East Greenland in 1983 and 2023 | Table R13 |
| 3 Results | Refit without the largest male count | Table R14 |
| 4 Discussion | Suicides and rates in 2014–2023 | Table R15 |
| Figure 1 | Fitted rates in all 17 districts | Figure R1 |

## Data

- BEELD1 is used for 1983–2001 and SUELDA1A for 2002–2023. The two tables overlap in 2002–2010 (Table R1). Moving the changeover to 2011 leaves the conclusions unchanged (Table R2).
- Neither death table states whether deaths are assigned to the district of residence or the district of death. The discontinued table SUELDA1 (deaths by cause, 1995–2013) from the same cause-of-death register assigns each death to the district where the deceased had an address. Together with the close agreement of the two tables in 2002–2010, this indicates that both tables use residence, consistent with the population denominators.
- Two district names in BEELD1 are harmonized: Avanersuaq to Qaanaaq and Illoqqortoormiut to Ittoqqortoormiit.
- Missing values ("-") occur only in the count columns and denote zero.
- Ivittuut is excluded because it recorded no suicides and its population fell to zero by 2020.
- The mid-year population is the average of the populations on 1 January of the year and the next.
- The analysis includes 1,972 suicides (1,508 among men and 464 among women) and 697 district-years for each sex (17 districts over 41 years).

## Methods

All quantities are computed separately for women and men.

**Expected suicides.** For district $d$ and year $t$,

$$E_{dt} = \sum_a m_a N_{dat},$$

where $N_{dat}$ is the mid-year population in age group $a$ and $m_a$ is the national suicide rate in that age group, pooled over 1983–2023 (Table R3). Age groups are 0–14, five-year groups from 15–19 to 55–59, and 60 and over. The standardized mortality ratio (SMR) is $O_{dt}/E_{dt}$, where $O_{dt}$ is the observed number of suicides. Multiplying the SMR by the national all-age rate (43.6 per 100,000 person-years for women and 125.0 for men) gives the indirectly age-standardized rate.

**Likelihood.** $O_{dt} \sim \text{Poisson}(\lambda_{dt})$, with $\log E_{dt}$ as an offset, so that the models describe the SMR $\lambda_{dt}/E_{dt}$.

**Linear model.**

$$\log \lambda_{dt} = \log E_{dt} + (\beta_0 + u_{0d}) + (\beta_1 + u_{1d})\,\tau_t,$$

where $\tau_t = (t - 2003)/10$ is time in decades from 2003, $\beta_0$ and $\beta_1$ are the national level in 2003 and the national trend per decade, and $(u_{0d}, u_{1d})$ are district deviations drawn from a common bivariate normal distribution.

**Smooth models.**

$$\log \lambda_{dt} = \log E_{dt} + \beta_0 + f(\tau_t) + f_d(\tau_t),$$

where $f$ is a national smooth trend and $f_d$ is a smooth deviation for district $d$ (a hierarchical generalized additive model with factor smooths), with basis dimensions $K = 5$ and $K = 8$. The models contain no indicator for East Greenland.

**Specification and sampling.**

| Model | Formula (brms) | Priors |
| --- | --- | --- |
| Linear | `O ~ t + (1 + t \| district) + offset(log(E))` | Intercept and slope normal(0, 1); district standard deviations half-normal(0, 0.5); correlation LKJ(2) |
| Smooth, K = 5 | `O ~ s(t, k = 5) + s(t, district, bs = "fs", k = 5) + offset(log(E))` | Intercept and linear part of the national smooth normal(0, 1); smoothing standard deviations half-normal(0, 1) |
| Smooth, K = 8 | As above with `k = 8` | As above |
| Negative binomial | Smooth model with K = 5 and a negative binomial likelihood | As above; shape gamma(2, 0.1) |

Each model is sampled with four chains of 4,000 iterations, of which 2,000 are warm-up, giving 8,000 draws. Sampling uses `adapt_delta = 0.99`, `max_treedepth = 12`, initial values of zero, and seed 2026. All models converged (Table R5).

**Stacking.** The three Poisson models for each sex are combined by stacking on leave-one-out predictive performance, approximated by Pareto-smoothed importance sampling (`loo::loo_model_weights`, method "stacking"; Yao et al., 2018). The approximation is reliable for every observation, with all Pareto k values below 0.7 (Table R6). Stacking gives the linear model 85% of the weight for women. For men, the weight is divided between the linear model (43%) and the smooth model with K = 8 (57%), so the comparison of 1983 and 2023 summarizes net change. The stacked posterior draws from each model in proportion to its weight, and the same draws are used for all years and for the posterior predictive check. The negative binomial model is used only as a sensitivity check.

**Summary measures.** The typical district is the geometric mean over districts, with each district weighted equally. The national rate in each year weights the district rates by their expected suicides in that year, which gives the national age-standardized rate implied by the models. The East Greenland level is the ratio of the geometric mean rates in East Greenland (Tasiilaq and Ittoqqortoormiit) and in the other districts, and the change ratio is the corresponding ratio of geometric mean changes.

**Evidence rule and intervals.** Richardson et al. (2004) classify an area as having elevated risk when the posterior probability that its relative risk exceeds one is above 0.8. In their simulations of disease maps, this rule kept the false-positive rate below 10% but had low sensitivity for excess risks of less than twofold, and they recommended a cutoff between 0.7 and 0.8. Accordingly, a posterior probability of an increase above 0.8 is treated as evidence of an increase and, by symmetry, a probability below 0.2 as evidence of a decrease. The rule is used as an exploratory criterion for surveillance rather than as a test. Intervals are equal-tailed 90% credible intervals.

## Tables

Unless stated otherwise, values are posterior medians from the stacked models with 90% credible intervals in parentheses. Pr(rise) is the posterior probability that the rate rose from 1983 to 2023. Districts are listed with East Greenland first and the others in order of the female rate over 1983–2023, as in Table 1 of the article.

### Table R1. Agreement of the two death tables, 2002–2010

Suicides by sex:

| Sex | BEELD1 | SUELDA1A |
| --- | ---: | ---: |
| Women | 104 | 108 |
| Men | 310 | 314 |

Exact agreement of the 306 annual district counts by sex (17 districts, 9 years, 2 sexes):

| Sex | All counts | Counts with a suicide in either table | Exact agreement among these |
| --- | ---: | ---: | ---: |
| Women | 96.7% | 60 | 55 (91.7%) |
| Men | 87.6% | 120 | 101 (84.2%) |
| Both | 92.2% | 180 | 156 (86.7%) |

Counts that differ between the tables (22 differ by one suicide and 2 by two):

| Sex | Year | District | BEELD1 | SUELDA1A |
| --- | --- | --- | ---: | ---: |
| Women | 2003 | Ilulissat | 1 | 2 |
| Women | 2003 | Paamiut | 1 | 2 |
| Women | 2008 | Sisimiut | 1 | 0 |
| Women | 2009 | Qaqortoq | 1 | 3 |
| Women | 2010 | Uummannaq | 1 | 2 |
| Men | 2003 | Nanortalik | 3 | 4 |
| Men | 2003 | Tasiilaq | 3 | 5 |
| Men | 2003 | Uummannaq | 3 | 2 |
| Men | 2004 | Tasiilaq | 9 | 10 |
| Men | 2005 | Nanortalik | 0 | 1 |
| Men | 2005 | Narsaq | 2 | 1 |
| Men | 2005 | Qasigiannguit | 3 | 2 |
| Men | 2005 | Tasiilaq | 5 | 4 |
| Men | 2006 | Nanortalik | 1 | 0 |
| Men | 2006 | Sisimiut | 3 | 2 |
| Men | 2007 | Qaanaaq | 1 | 2 |
| Men | 2008 | Ilulissat | 3 | 4 |
| Men | 2008 | Nuuk | 6 | 7 |
| Men | 2009 | Ilulissat | 3 | 2 |
| Men | 2009 | Kangaatsiaq | 1 | 2 |
| Men | 2009 | Qaanaaq | 0 | 1 |
| Men | 2009 | Sisimiut | 3 | 4 |
| Men | 2010 | Nanortalik | 1 | 2 |
| Men | 2010 | Uummannaq | 8 | 7 |

The agreement is consistent with routine register revisions but does not by itself establish that both tables assign deaths by the same rule. Assignment by residence in both tables is an inference (see Data).

### Table R2. Changeover moved from 2002 to 2011

BEELD1 is used through 2010 and SUELDA1A from 2011. The national rates and expected suicides are rebuilt from the resulting counts, and the three candidate models are refitted.

| Sex | Measure | Changeover 2002 | Changeover 2011 |
| --- | --- | ---: | ---: |
| Women | Change, typical district | 1.42 (1.07–1.87) | 1.40 (1.06–1.85) |
| Women | Change, outside East Greenland | 1.33 (0.98–1.78) | 1.31 (0.97–1.76) |
| Women | East Greenland level, 2003 | 2.53 (1.80–3.43) | 2.59 (1.88–3.47) |
| Women | East Greenland change ratio | 1.66 (0.96–3.69) | 1.69 (0.99–3.82) |
| Women | Stacking weights (linear, K = 5, K = 8) | 0.85, 0.11, 0.04 | 0.89, 0.11, 0.00 |
| Men | Change, typical district | 0.97 (0.80–1.19) | 0.96 (0.79–1.18) |
| Men | Change, outside East Greenland | 0.96 (0.79–1.20) | 0.95 (0.77–1.19) |
| Men | East Greenland level, 2003 | 2.48 (2.06–3.00) | 2.46 (2.05–2.98) |
| Men | East Greenland change ratio | 1.06 (0.66–1.68) | 1.06 (0.68–1.70) |
| Men | Stacking weights (linear, K = 5, K = 8) | 0.43, 0.00, 0.57 | 0.43, 0.00, 0.57 |

Pr(rise) by district:

| District | Women, changeover 2002 | Women, changeover 2011 | Men, changeover 2002 | Men, changeover 2011 |
| --- | ---: | ---: | ---: | ---: |
| Tasiilaq | 0.99 | 1.00 | 0.58 | 0.57 |
| Ittoqqortoormiit | 0.95 | 0.96 | 0.48 | 0.48 |
| Paamiut | 0.74 | 0.74 | 0.52 | 0.51 |
| Qaanaaq | 0.94 | 0.94 | 0.64 | 0.61 |
| Upernavik | 0.86 | 0.87 | 0.48 | 0.46 |
| Nanortalik | 0.87 | 0.87 | 0.56 | 0.54 |
| Narsaq | 0.86 | 0.86 | 0.30 | 0.30 |
| Qaqortoq | 0.90 | 0.87 | 0.30 | 0.29 |
| Ilulissat | 0.94 | 0.93 | 0.01 | 0.01 |
| Aasiaat | 0.69 | 0.68 | 0.68 | 0.68 |
| Uummannaq | 0.75 | 0.71 | 0.76 | 0.78 |
| Maniitsoq | 0.81 | 0.81 | 0.51 | 0.50 |
| Qasigiannguit | 0.59 | 0.60 | 0.58 | 0.58 |
| Sisimiut | 0.80 | 0.81 | 0.72 | 0.72 |
| Nuuk | 0.27 | 0.26 | <0.01 | <0.01 |
| Qeqertarsuaq | 0.63 | 0.63 | 0.54 | 0.53 |
| Kangaatsiaq | 0.68 | 0.66 | 0.76 | 0.74 |

With the changeover in 2011, the same ten districts show evidence of a female increase, and the evidence for men again indicates declines only in Nuuk and Ilulissat.

### Table R3. National suicide rates by sex and age, 1983–2023

| Age | Women, suicides | Women, rate | Men, suicides | Men, rate |
| --- | ---: | ---: | ---: | ---: |
| 0–14 | 16 | 5.9 | 23 | 8.1 |
| 15–19 | 106 | 127.0 | 261 | 299.4 |
| 20–24 | 87 | 98.4 | 366 | 391.3 |
| 25–29 | 65 | 70.9 | 236 | 234.1 |
| 30–34 | 45 | 50.5 | 146 | 143.0 |
| 35–39 | 30 | 37.4 | 107 | 108.8 |
| 40–44 | 35 | 47.9 | 109 | 116.1 |
| 45–49 | 21 | 31.2 | 82 | 94.1 |
| 50–54 | 21 | 34.1 | 69 | 86.9 |
| 55–59 | 17 | 33.0 | 45 | 67.9 |
| 60+ | 21 | 19.6 | 64 | 55.8 |

Rates are per 100,000 person-years in the 17 districts. The all-age rates are 43.6 for women and 125.0 for men. These rates are used to compute expected suicides.

### Table R4. Direct and indirect age standardization

Age-standardized rates per 100,000 by district, 1983–2023:

| District | Women, indirect | Women, direct | Men, indirect | Men, direct |
| --- | ---: | ---: | ---: | ---: |
| Tasiilaq | 143.0 | 138.7 | 322.9 | 313.4 |
| Ittoqqortoormiit | 118.4 | 122.4 | 367.2 | 374.7 |
| Paamiut | 70.7 | 73.1 | 153.3 | 152.3 |
| Qaanaaq | 65.4 | 63.2 | 199.7 | 198.3 |
| Upernavik | 60.8 | 62.5 | 144.4 | 143.1 |
| Nanortalik | 47.5 | 46.8 | 152.2 | 153.5 |
| Narsaq | 47.6 | 48.2 | 148.4 | 148.1 |
| Qaqortoq | 45.6 | 46.3 | 110.0 | 110.3 |
| Ilulissat | 42.6 | 42.5 | 145.2 | 145.3 |
| Aasiaat | 37.7 | 37.3 | 122.2 | 124.6 |
| Uummannaq | 34.6 | 34.3 | 146.2 | 145.8 |
| Maniitsoq | 33.4 | 33.8 | 107.7 | 107.7 |
| Qasigiannguit | 32.8 | 34.1 | 156.3 | 157.9 |
| Sisimiut | 28.6 | 28.6 | 77.4 | 77.3 |
| Nuuk | 27.4 | 27.4 | 78.6 | 77.1 |
| Qeqertarsuaq | 26.5 | 26.8 | 133.1 | 136.2 |
| Kangaatsiaq | 23.5 | 25.4 | 116.7 | 120.3 |

Ratio of East Greenland to the other districts, from observed counts pooled over each period:

| Sex | Period | Indirect | Direct |
| --- | --- | ---: | ---: |
| Women | 1983–1996 | 2.44 | 2.25 |
| Women | 1997–2010 | 3.92 | 3.95 |
| Women | 2011–2023 | 5.02 | 5.13 |
| Men | 1983–1996 | 2.47 | 2.26 |
| Men | 1997–2010 | 3.25 | 3.21 |
| Men | 2011–2023 | 3.20 | 3.35 |

Direct standardization uses the population of the 17 districts over 1983–2023 as the standard, so both methods give the national rates of 43.6 for women and 125.0 for men. Because direct standardization requires age-specific rates, which are mostly zero in single district-years, it is applied to totals rather than to the modeled trends. Directly standardized district rates lie between 3% below and 8% above the indirect rates, and the same districts have rates above the national rate under both methods. The period ratios differ by less than 10% between the methods.

### Table R5. MCMC diagnostics

| Model | Max R-hat | Min ESS ratio | Divergent transitions |
| --- | ---: | ---: | ---: |
| Women, linear | 1.002 | 0.24 | 0 |
| Men, linear | 1.003 | 0.18 | 0 |
| Women, smooth (K = 5) | 1.003 | 0.22 | 0 |
| Men, smooth (K = 5) | 1.002 | 0.26 | 0 |
| Women, smooth (K = 8) | 1.003 | 0.17 | 0 |
| Men, smooth (K = 8) | 1.002 | 0.28 | 0 |
| Women, negative binomial | 1.002 | 0.26 | 0 |
| Men, negative binomial | 1.004 | 0.29 | 0 |

### Table R6. Leave-one-out comparison and stacking weights

| Sex | Model | elpd difference | SE | Stacking weight | Max Pareto k |
| --- | --- | ---: | ---: | ---: | ---: |
| Women | Linear | 0.0 | 0.0 | 0.85 | 0.35 |
| Women | Smooth (K = 8) | -2.5 | 2.6 | 0.04 | 0.40 |
| Women | Smooth (K = 5) | -3.9 | 3.3 | 0.11 | 0.42 |
| Men | Smooth (K = 8) | 0.0 | 0.0 | 0.57 | 0.55 |
| Men | Linear | -1.2 | 3.6 | 0.43 | 0.35 |
| Men | Smooth (K = 5) | -2.2 | 1.9 | 0.00 | 0.57 |

The elpd difference is the difference in expected log predictive density from the best model for each sex. All Pareto k values are below 0.7.

### Table R7. Summary measures

| Sex | Measure | Median | 90% interval | Pr(> 1) |
| --- | --- | ---: | ---: | ---: |
| Women | Change, typical district | 1.42 | 1.07–1.87 | 0.98 |
| Women | Change, typical district outside East Greenland | 1.33 | 0.98–1.78 | 0.94 |
| Women | East Greenland level, 2003 | 2.53 | 1.80–3.43 | 1.00 |
| Women | East Greenland change ratio | 1.66 | 0.96–3.69 | 0.93 |
| Women | National change | 1.28 | 0.99–1.66 | 0.94 |
| Men | Change, typical district | 0.97 | 0.80–1.19 | 0.39 |
| Men | Change, typical district outside East Greenland | 0.96 | 0.79–1.20 | 0.38 |
| Men | East Greenland level, 2003 | 2.48 | 2.06–3.00 | 1.00 |
| Men | East Greenland change ratio | 1.06 | 0.66–1.68 | 0.57 |
| Men | National change | 0.78 | 0.66–0.95 | 0.02 |

Changes are ratios of the 2023 to the 1983 rate. Pr(> 1) is the posterior probability that the ratio exceeds one.

### Table R8. Suicides, rates, and change by district

| Sex | District | Suicides | Expected | Observed rate | Fitted 1983 | Fitted 2023 | Change | Pr(rise) |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Women | Tasiilaq | 83 | 25.3 | 143 | 82 (46–120) | 195 (134–272) | 2.38 (1.32–4.85) | 0.99 |
| Women | Ittoqqortoormiit | 11 | 4.0 | 118 | 57 (27–103) | 119 (57–250) | 2.02 (0.99–6.00) | 0.95 |
| Women | Paamiut | 26 | 16.0 | 71 | 55 (37–87) | 72 (35–118) | 1.32 (0.53–2.39) | 0.74 |
| Women | Qaanaaq | 10 | 6.7 | 65 | 41 (19–69) | 78 (41–152) | 1.83 (0.96–5.29) | 0.94 |
| Women | Upernavik | 31 | 22.2 | 61 | 45 (24–68) | 67 (34–102) | 1.48 (0.77–2.84) | 0.86 |
| Women | Narsaq | 17 | 15.6 | 48 | 37 (22–57) | 56 (30–96) | 1.51 (0.75–3.15) | 0.86 |
| Women | Nanortalik | 20 | 18.3 | 48 | 38 (23–58) | 58 (33–97) | 1.52 (0.78–3.18) | 0.87 |
| Women | Qaqortoq | 31 | 29.7 | 46 | 36 (22–52) | 55 (35–85) | 1.54 (0.86–3.02) | 0.90 |
| Women | Ilulissat | 39 | 39.9 | 43 | 33 (19–47) | 53 (36–78) | 1.61 (0.96–3.29) | 0.94 |
| Women | Aasiaat | 26 | 30.0 | 38 | 35 (23–57) | 42 (25–67) | 1.20 (0.57–2.13) | 0.69 |
| Women | Uummannaq | 16 | 20.1 | 35 | 31 (18–49) | 41 (22–67) | 1.30 (0.63–2.55) | 0.75 |
| Women | Maniitsoq | 22 | 28.7 | 33 | 30 (18–45) | 42 (24–68) | 1.38 (0.73–2.85) | 0.81 |
| Women | Qasigiannguit | 9 | 12.0 | 33 | 34 (20–60) | 37 (17–69) | 1.11 (0.40–2.20) | 0.59 |
| Women | Sisimiut | 32 | 48.8 | 29 | 26 (15–38) | 35 (22–52) | 1.35 (0.74–2.70) | 0.80 |
| Women | Nuuk | 80 | 127.3 | 27 | 32 (22–49) | 25 (17–36) | 0.80 (0.41–1.42) | 0.27 |
| Women | Qeqertarsuaq | 5 | 8.2 | 26 | 31 (17–56) | 35 (15–69) | 1.17 (0.43–2.43) | 0.63 |
| Women | Kangaatsiaq | 6 | 11.1 | 24 | 28 (15–48) | 33 (16–63) | 1.22 (0.51–2.72) | 0.68 |
| Men | Ittoqqortoormiit | 37 | 12.6 | 367 | 278 (162–438) | 274 (142–469) | 0.98 (0.47–1.98) | 0.48 |
| Men | Tasiilaq | 193 | 74.7 | 323 | 260 (148–359) | 272 (165–377) | 1.06 (0.69–1.66) | 0.58 |
| Men | Qaanaaq | 34 | 21.3 | 200 | 161 (93–251) | 186 (109–299) | 1.15 (0.61–2.26) | 0.64 |
| Men | Qasigiannguit | 48 | 38.4 | 156 | 141 (89–203) | 152 (95–235) | 1.08 (0.61–1.97) | 0.58 |
| Men | Paamiut | 66 | 53.8 | 153 | 147 (101–203) | 150 (97–227) | 1.02 (0.61–1.80) | 0.52 |
| Men | Nanortalik | 73 | 60.0 | 152 | 135 (84–189) | 141 (86–210) | 1.05 (0.61–1.85) | 0.56 |
| Men | Narsaq | 60 | 50.6 | 148 | 148 (95–209) | 125 (76–187) | 0.84 (0.48–1.50) | 0.30 |
| Men | Uummannaq | 80 | 68.4 | 146 | 128 (86–178) | 160 (110–233) | 1.25 (0.76–2.22) | 0.76 |
| Men | Ilulissat | 149 | 128.3 | 145 | 202 (152–263) | 102 (72–155) | 0.51 (0.31–0.85) | 0.01 |
| Men | Upernavik | 86 | 74.4 | 144 | 140 (92–197) | 137 (95–192) | 0.98 (0.59–1.68) | 0.48 |
| Men | Qeqertarsuaq | 28 | 26.3 | 133 | 135 (85–210) | 140 (84–238) | 1.04 (0.56–2.03) | 0.54 |
| Men | Aasiaat | 92 | 94.1 | 122 | 123 (88–177) | 141 (99–220) | 1.15 (0.71–1.93) | 0.68 |
| Men | Kangaatsiaq | 33 | 35.4 | 117 | 99 (55–155) | 131 (82–212) | 1.33 (0.70–2.85) | 0.76 |
| Men | Qaqortoq | 82 | 93.2 | 110 | 124 (87–173) | 104 (72–158) | 0.85 (0.50–1.45) | 0.30 |
| Men | Maniitsoq | 86 | 99.8 | 108 | 113 (80–154) | 113 (78–178) | 1.01 (0.61–1.75) | 0.51 |
| Men | Nuuk | 257 | 408.6 | 79 | 117 (91–147) | 52 (39–67) | 0.44 (0.30–0.65) | <0.01 |
| Men | Sisimiut | 104 | 168.0 | 77 | 73 (48–100) | 87 (62–124) | 1.21 (0.73–2.11) | 0.72 |

Suicides and expected suicides are totals for 1983–2023. The observed rate is the indirectly age-standardized rate per 100,000 person-years for 1983–2023. Fitted rates are per 100,000. Change is the ratio of the 2023 to the 1983 fitted rate. Districts are ordered by the observed rate within each sex. To three decimals, Pr(rise) for women in Sisimiut is 0.803. Under the linear model, which carries 85% of the stacking weight for women, the probability is 0.802 with a Monte Carlo standard error of 0.005, so Sisimiut lies within simulation error of the 0.8 threshold.

### Table R9. Female-to-male ratio of rates

Pr(rise) of the female-to-male ratio by district, 1983–2023:

| District | Pr(rise) |
| --- | ---: |
| Ilulissat | 0.99 |
| Tasiilaq | 0.96 |
| Qaqortoq | 0.90 |
| Nuuk | 0.90 |
| Ittoqqortoormiit | 0.88 |
| Narsaq | 0.87 |
| Qaanaaq | 0.80 |
| Upernavik | 0.80 |
| Nanortalik | 0.77 |
| Maniitsoq | 0.74 |
| Paamiut | 0.67 |
| Sisimiut | 0.60 |
| Qeqertarsuaq | 0.56 |
| Aasiaat | 0.53 |
| Uummannaq | 0.53 |
| Qasigiannguit | 0.50 |
| Kangaatsiaq | 0.44 |

To three decimals, Qaanaaq is 0.805 and Upernavik 0.796, so the ratio rose with probability above 0.8 in seven districts. The probabilities combine draws from the stacked posteriors for women and men, which share no data or parameters. The posterior probability that Tasiilaq had the highest female rate in 2023 is 0.85.

National female-to-male ratio:

| Quantity | Median | 90% interval |
| --- | ---: | ---: |
| Ratio, 1983 | 0.28 | 0.23–0.35 |
| Ratio, 2023 | 0.46 | 0.37–0.56 |
| Change, 2023/1983 | 1.64 | 1.19–2.23 |
| Share of the change due to Nuuk and Ilulissat | 0.54 | 0.30–1.28 |

The posterior probability that the national ratio rose is 0.99. The share is based on a counterfactual in which the male rates of Nuuk and Ilulissat remain at their 1983 levels in 2023 and all other fitted rates are unchanged. It is the resulting reduction in the log change of the national ratio. A share above one means that the two districts could account for the whole increase.

### Table R10. Summary measures under each candidate model

| Sex | Model | Change, typical | Change, outside East | East level, 2003 | East change ratio |
| --- | --- | ---: | ---: | ---: | ---: |
| Women | Linear | 1.42 (1.08–1.86) [0.98] | 1.34 (1.00–1.78) [0.95] | 2.60 (1.95–3.48) | 1.61 (0.98–3.20) [0.94] |
| Women | Smooth (K = 5) | 1.41 (1.03–1.93) [0.96] | 1.25 (0.90–1.75) [0.87] | 2.04 (1.51–2.73) | 2.67 (1.12–6.34) [0.97] |
| Women | Smooth (K = 8) | 1.42 (1.04–1.90) [0.97] | 1.38 (1.00–1.86) [0.95] | 2.10 (1.53–2.87) | 1.22 (0.69–2.53) [0.69] |
| Women | Negative binomial | 1.40 (1.02–1.93) [0.96] | 1.24 (0.89–1.75) [0.86] | 1.98 (1.49–2.65) | 2.70 (1.10–6.60) [0.96] |
| Men | Linear | 0.93 (0.79–1.09) [0.22] | 0.90 (0.76–1.08) [0.17] | 2.44 (2.07–2.86) | 1.21 (0.80–1.82) [0.78] |
| Men | Smooth (K = 5) | 1.05 (0.87–1.30) [0.67] | 1.04 (0.85–1.28) [0.62] | 2.42 (1.99–2.99) | 1.12 (0.63–2.06) [0.63] |
| Men | Smooth (K = 8) | 1.01 (0.82–1.24) [0.52] | 1.01 (0.83–1.25) [0.53] | 2.51 (2.05–3.08) | 0.95 (0.62–1.47) [0.42] |
| Men | Negative binomial | 1.04 (0.85–1.27) [0.61] | 1.02 (0.83–1.26) [0.56] | 2.32 (1.90–2.88) | 1.13 (0.62–2.10) [0.63] |

Values in brackets are posterior probabilities that the ratio exceeds one. The East Greenland level exceeds one with probability 1.00 under every model. The national change is computed for the stacked models only (Table R7).

### Table R11. Pr(rise) by district and model

Women:

| District | Stacked | Linear | Smooth, K = 5 | Smooth, K = 8 | Negative binomial |
| --- | ---: | ---: | ---: | ---: | ---: |
| Tasiilaq | 0.99 | 1.00 | 1.00 | 0.94 | 1.00 |
| Ittoqqortoormiit | 0.95 | 0.96 | 0.91 | 0.77 | 0.92 |
| Paamiut | 0.74 | 0.80 | 0.37 | 0.41 | 0.40 |
| Qaanaaq | 0.94 | 0.94 | 0.94 | 0.88 | 0.93 |
| Upernavik | 0.86 | 0.88 | 0.72 | 0.70 | 0.74 |
| Nanortalik | 0.87 | 0.88 | 0.78 | 0.81 | 0.78 |
| Narsaq | 0.86 | 0.87 | 0.76 | 0.78 | 0.75 |
| Qaqortoq | 0.90 | 0.91 | 0.83 | 0.84 | 0.83 |
| Ilulissat | 0.94 | 0.93 | 0.92 | 0.93 | 0.90 |
| Aasiaat | 0.69 | 0.72 | 0.48 | 0.69 | 0.49 |
| Uummannaq | 0.75 | 0.77 | 0.57 | 0.74 | 0.58 |
| Maniitsoq | 0.81 | 0.82 | 0.74 | 0.85 | 0.73 |
| Qasigiannguit | 0.59 | 0.62 | 0.33 | 0.62 | 0.33 |
| Sisimiut | 0.80 | 0.80 | 0.76 | 0.90 | 0.73 |
| Nuuk | 0.27 | 0.30 | 0.05 | 0.28 | 0.08 |
| Qeqertarsuaq | 0.63 | 0.66 | 0.43 | 0.70 | 0.43 |
| Kangaatsiaq | 0.68 | 0.69 | 0.55 | 0.79 | 0.55 |

Men:

| District | Stacked | Linear | Smooth, K = 5 | Smooth, K = 8 | Negative binomial |
| --- | ---: | ---: | ---: | ---: | ---: |
| Tasiilaq | 0.58 | 0.57 | 0.71 | 0.59 | 0.68 |
| Ittoqqortoormiit | 0.48 | 0.63 | 0.60 | 0.36 | 0.60 |
| Paamiut | 0.52 | 0.47 | 0.58 | 0.56 | 0.58 |
| Qaanaaq | 0.64 | 0.66 | 0.78 | 0.62 | 0.76 |
| Upernavik | 0.48 | 0.41 | 0.55 | 0.52 | 0.52 |
| Nanortalik | 0.56 | 0.56 | 0.63 | 0.57 | 0.63 |
| Narsaq | 0.30 | 0.26 | 0.30 | 0.35 | 0.29 |
| Qaqortoq | 0.30 | 0.21 | 0.31 | 0.37 | 0.30 |
| Ilulissat | 0.01 | <0.01 | 0.01 | 0.03 | 0.01 |
| Aasiaat | 0.68 | 0.61 | 0.77 | 0.74 | 0.76 |
| Uummannaq | 0.76 | 0.71 | 0.86 | 0.81 | 0.84 |
| Maniitsoq | 0.51 | 0.33 | 0.59 | 0.65 | 0.55 |
| Qasigiannguit | 0.58 | 0.56 | 0.68 | 0.60 | 0.66 |
| Sisimiut | 0.72 | 0.56 | 0.81 | 0.85 | 0.78 |
| Nuuk | <0.01 | <0.01 | <0.01 | <0.01 | <0.01 |
| Qeqertarsuaq | 0.54 | 0.46 | 0.62 | 0.61 | 0.61 |
| Kangaatsiaq | 0.76 | 0.69 | 0.89 | 0.82 | 0.88 |

For women, Tasiilaq, Qaanaaq, Qaqortoq, and Ilulissat exceed 0.8 under every model. Among the ten districts with evidence of an increase in the stacked model, the lowest probability under any model is 0.704 (Upernavik, K = 8). Under the linear model, Paamiut is 0.804 and Sisimiut 0.802 to three decimals. For men, Nuuk and Ilulissat are below 0.2 under every model, while the smooth and negative binomial models exceed 0.8 in Kangaatsiaq and Uummannaq, and the smooth models also in Sisimiut.

### Table R12. Posterior predictive check

| Sex | Statistic | Observed | Replicated median | 90% interval |
| --- | --- | ---: | ---: | ---: |
| Women | Share of district-years with no suicide | 0.59 | 0.58 | 0.54–0.61 |
| Women | Largest annual district count | 8 | 6 | 5–8 |
| Men | Share of district-years with no suicide | 0.23 | 0.22 | 0.19–0.25 |
| Men | Largest annual district count | 18 | 13 | 11–17 |

The largest male count, 18 suicides in Nuuk in 1984, lies above the replicated interval. Table R14 reports a refit without this observation.

### Table R13. Period averages and East Greenland in other years

Average fitted rates in 1983–1992 are compared with those in 2014–2023. Ten-year averages reduce the influence of the edge years, where fitted rates are least constrained by the data, and the late period matches the recent counts in Table R15.

| Sex | Measure | 1983 and 2023 | 1983–1992 and 2014–2023 |
| --- | --- | ---: | ---: |
| Women | Change, typical district | 1.42 (1.07–1.87) [0.98] | 1.31 (1.06–1.63) [0.98] |
| Women | Change, outside East Greenland | 1.33 (0.98–1.78) [0.94] | 1.25 (0.99–1.57) [0.95] |
| Women | National change | 1.28 (0.99–1.66) [0.94] | 1.23 (1.01–1.50) [0.96] |
| Women | East Greenland change ratio | 1.66 (0.96–3.69) [0.93] | 1.48 (0.97–2.71) [0.93] |
| Men | Change, typical district | 0.97 (0.80–1.19) [0.39] | 0.94 (0.83–1.07) [0.21] |
| Men | Change, outside East Greenland | 0.96 (0.79–1.20) [0.38] | 0.94 (0.82–1.07) [0.20] |
| Men | National change | 0.78 (0.66–0.95) [0.02] | 0.80 (0.71–0.89) [<0.01] |
| Men | East Greenland change ratio | 1.06 (0.66–1.68) [0.57] | 1.03 (0.73–1.48) [0.55] |

Values in brackets are posterior probabilities that the ratio exceeds one.

Pr(rise) by district, period averages:

| District | Women | Men |
| --- | ---: | ---: |
| Tasiilaq | 1.00 | 0.45 |
| Ittoqqortoormiit | 0.95 | 0.45 |
| Paamiut | 0.75 | 0.46 |
| Qaanaaq | 0.94 | 0.61 |
| Upernavik | 0.87 | 0.43 |
| Nanortalik | 0.87 | 0.52 |
| Narsaq | 0.86 | 0.23 |
| Qaqortoq | 0.91 | 0.25 |
| Ilulissat | 0.94 | <0.01 |
| Aasiaat | 0.69 | 0.66 |
| Uummannaq | 0.76 | 0.72 |
| Maniitsoq | 0.82 | 0.41 |
| Qasigiannguit | 0.59 | 0.54 |
| Sisimiut | 0.80 | 0.69 |
| Nuuk | 0.27 | <0.01 |
| Qeqertarsuaq | 0.64 | 0.50 |
| Kangaatsiaq | 0.68 | 0.75 |

For women, the same ten districts exceed 0.8 (Sisimiut is 0.804 to three decimals). For men, only Nuuk and Ilulissat are below 0.2.

Ratio of the East Greenland rate to that in the other districts:

| Sex | 1983 | 2003 | 2023 | 1983–1992 | 2014–2023 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Women | 1.97 (1.15–3.00) | 2.53 (1.80–3.43) | 3.31 (2.14–5.36) | 2.08 (1.32–3.03) | 3.12 (2.10–4.71) |
| Men | 2.07 (1.40–2.75) | 2.48 (2.06–3.00) | 2.18 (1.35–3.28) | 2.20 (1.71–2.75) | 2.26 (1.65–3.12) |

### Table R14. Refit without the largest male count

The male models are refitted without the 18 suicides in Nuuk in 1984, which lie above the replicated interval of the posterior predictive check (Table R12).

| Measure | All data | Without Nuuk 1984 |
| --- | ---: | ---: |
| Change, typical district | 0.97 (0.80–1.19) [0.39] | 1.00 (0.82–1.25) [0.52] |
| Change, outside East Greenland | 0.96 (0.79–1.20) [0.38] | 0.99 (0.81–1.23) [0.48] |
| East Greenland level, 2003 | 2.48 (2.06–3.00) | 2.52 (2.08–3.10) |
| East Greenland change ratio | 1.06 (0.66–1.68) [0.57] | 1.11 (0.77–1.61) [0.68] |
| Stacking weights (linear, K = 5, K = 8) | 0.43, 0.00, 0.57 | 0.20, 0.00, 0.80 |

Values in brackets are posterior probabilities that the ratio exceeds one.

Change and Pr(rise) by district, men:

| District | All data: change | All data: Pr(rise) | Without Nuuk 1984: change | Without Nuuk 1984: Pr(rise) |
| --- | ---: | ---: | ---: | ---: |
| Tasiilaq | 1.06 | 0.58 | 1.13 | 0.69 |
| Ittoqqortoormiit | 0.98 | 0.48 | 1.06 | 0.57 |
| Paamiut | 1.02 | 0.52 | 1.04 | 0.55 |
| Qaanaaq | 1.15 | 0.64 | 1.14 | 0.65 |
| Upernavik | 0.98 | 0.48 | 1.01 | 0.51 |
| Nanortalik | 1.05 | 0.56 | 1.05 | 0.57 |
| Narsaq | 0.84 | 0.30 | 0.91 | 0.38 |
| Qaqortoq | 0.85 | 0.30 | 0.88 | 0.34 |
| Ilulissat | 0.51 | 0.01 | 0.61 | 0.06 |
| Aasiaat | 1.15 | 0.68 | 1.12 | 0.66 |
| Uummannaq | 1.25 | 0.76 | 1.23 | 0.76 |
| Maniitsoq | 1.01 | 0.51 | 1.04 | 0.55 |
| Qasigiannguit | 1.08 | 0.58 | 1.08 | 0.59 |
| Sisimiut | 1.21 | 0.72 | 1.17 | 0.70 |
| Nuuk | 0.44 | <0.01 | 0.58 | 0.02 |
| Qeqertarsuaq | 1.04 | 0.54 | 1.05 | 0.56 |
| Kangaatsiaq | 1.33 | 0.76 | 1.22 | 0.71 |

Changes in this table are posterior medians.

### Table R15. Suicides and age-standardized rates, 2014–2023

| District | Women, suicides | Women, rate | Men, suicides | Men, rate |
| --- | ---: | ---: | ---: | ---: |
| Tasiilaq | 25 | 181 | 37 | 273 |
| Ittoqqortoormiit | 4 | 241 | 7 | 371 |
| Paamiut | 2 | 33 | 11 | 153 |
| Qaanaaq | 4 | 121 | 7 | 196 |
| Upernavik | 4 | 32 | 19 | 133 |
| Nanortalik | 5 | 72 | 11 | 128 |
| Narsaq | 4 | 58 | 10 | 129 |
| Qaqortoq | 11 | 72 | 19 | 119 |
| Ilulissat | 14 | 63 | 26 | 107 |
| Aasiaat | 7 | 44 | 23 | 142 |
| Uummannaq | 3 | 29 | 16 | 139 |
| Maniitsoq | 4 | 31 | 18 | 113 |
| Qasigiannguit | 2 | 37 | 8 | 153 |
| Sisimiut | 10 | 34 | 28 | 88 |
| Nuuk | 22 | 25 | 43 | 46 |
| Qeqertarsuaq | 0 | 0 | 9 | 230 |
| Kangaatsiaq | 2 | 37 | 9 | 151 |
| Greenland | 123 | 48 | 301 | 107 |

Rates are indirectly age-standardized rates per 100,000 person-years, using the expected suicides of the main analysis. The seven districts named in the Discussion (Tasiilaq, Ittoqqortoormiit, Qaanaaq, Upernavik, Nanortalik, Narsaq, and Qaqortoq) account for 57 female suicides (rate 94) and 110 male suicides (rate 168). Nuuk and Ilulissat together account for 36 female suicides (rate 33) and 69 male suicides (rate 59).

### Figure R1. Fitted rates in all 17 districts

`figureR1.pdf` shows the fitted suicide rates per 100,000 by sex in all 17 districts, 1983–2023, as posterior medians from the stacked models with 90% credible intervals. Each panel has its own logarithmic vertical scale.

## References

Richardson, S., Thomson, A., Best, N., & Elliott, P. (2004). Interpreting posterior relative risk estimates in disease-mapping studies. *Environmental Health Perspectives*, 112(9), 1016–1025. https://doi.org/10.1289/ehp.6740

Statistics Greenland. (2012). *Deaths by time, district, cause of death, sex and age* (Table BEELD1) [Data set]. https://bank.stat.gl/BEELD1

Statistics Greenland. (2015). *Causes of death by causes, district, age, time and sex* (Table SUELDA1) [Data set]. https://bank.stat.gl/pxweb/en/Greenland/Greenland__SU__SU99/SUXLDA1.px

Statistics Greenland. (2025). *Underlying causes of death (a-list) 2002–2023* (Table SUELDA1A) [Data set]. https://bank.stat.gl/SUELDA1A

Statistics Greenland. (2026). *Population in districts and municipalities January 1st 1977–2026* (Table BEESTC) [Data set]. https://bank.stat.gl/BEESTC

Yao, Y., Vehtari, A., Simpson, D., & Gelman, A. (2018). Using stacking to average Bayesian predictive distributions (with discussion). *Bayesian Analysis*, 13(3), 917–1007. https://doi.org/10.1214/17-BA1091