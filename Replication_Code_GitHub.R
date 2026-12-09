# Fig. 1. Distribution of county share aged 65+, 1970 vs 2020 (ggplot2)
# Input: county_pct65_1970_2020.csv
#   columns: GISJOIN, STATE, COUNTY, year, total, age65, pct65
# Puerto Rico is already excluded from the file; Yellowstone National Park is dropped below.

library(readr)
library(dplyr)
library(tidyr)
library(ggplot2)
library(scales)

setwd("")

counties <- read_csv("county_pct65_1970_2020(1).csv", show_col_types = FALSE) |>
  filter(COUNTY != "Yellowstone National Park") |>
  mutate(year = factor(year))

# Medians (dotted lines) and counts at or above 20% (corner note)
summ <- counties |>
  group_by(year) |>
  summarise(median = median(pct65),
            n_20   = sum(pct65 >= 20),
            pct_20 = 100 * mean(pct65 >= 20),
            .groups = "drop")

thresholds <- tibble(x = c(7, 14, 20), label = c("7%", "14%", "20%"))
year_cols  <- c("1970" = "#6baed6", "2020" = "#08306b")

note <- sprintf("Counties at or above 20%%\n1970: %s (%.0f%%)\n2020: %s (%.0f%%)",
                comma(summ$n_20[1]), summ$pct_20[1],
                comma(summ$n_20[2]), summ$pct_20[2])

# 1-point bins, empty bins filled in, so the fill has no internal bin lines
bins <- counties |>
  mutate(bin = floor(pct65)) |>
  count(year, bin) |>
  complete(year, bin = 0:61, fill = list(n = 0)) |>
  mutate(mid = bin + 0.5)

p <- ggplot(bins) +
  # shaded distributions
  geom_col(aes(x = mid, y = n, fill = year), width = 1, alpha = 0.25,
           position = "identity", colour = NA) +
  # outline drawn once around each distribution
  geom_step(aes(x = bin, y = n, colour = year), direction = "hv",
            linewidth = 0.8) +
  # 7%, 14%, 20% thresholds in red
  geom_vline(data = thresholds, aes(xintercept = x),
             colour = "#b2182b", linetype = "dashed", linewidth = 0.5) +
  geom_text(data = thresholds, aes(x = x, y = Inf, label = label),
            inherit.aes = FALSE, colour = "#b2182b", size = 3.2,
            hjust = -0.15, vjust = 1.5) +
  # median county in each year (dotted)
  geom_vline(data = summ, aes(xintercept = median, colour = year),
             linetype = "dotted", linewidth = 0.7) +
  # year labels (no median text)
  annotate("text", x = 4.5, y = 360, label = "1970", colour = year_cols[["1970"]],
           fontface = "bold", size = 3.8) +
  annotate("text", x = 26.5, y = 280, label = "2020", colour = year_cols[["2020"]],
           fontface = "bold", size = 3.8) +
  # corner note, no border
  annotate("text", x = Inf, y = Inf, label = note,
           hjust = 1.05, vjust = 2.2, size = 3.3, lineheight = 1.1) +
  scale_fill_manual(values = year_cols, guide = "none") +
  scale_colour_manual(values = year_cols, guide = "none") +
  scale_x_continuous(labels = label_percent(scale = 1), breaks = seq(0, 45, 5),
                     expand = expansion(mult = c(0, 0.01))) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.08))) +
  coord_cartesian(xlim = c(0, 45)) +
  labs(x = "Share of county population aged 65 and older",
       y = "Number of counties") +
  theme_bw(base_size = 11) +
  theme(panel.grid.major.y = element_line(colour = "grey90", linewidth = 0.3))

p

ggsave("Fig1_county_histogram_1970_2020.png", p, width = 8, height = 5, dpi = 300)
ggsave("Fig1_county_histogram_1970_2020.pdf", p, width = 8, height = 5)

##Section 2
a38 <- paste0("A38", c(outer(LETTERS, LETTERS[1:4], function(s, f) paste0(f, s))))[1:101]
nhgis_file <- "nhgis0020_ts_nominal_county.csv"
file.exists(nhgis_file)   # If file is there then TRUE

raw <- read_csv(nhgis_file, show_col_types = FALSE) |>
  filter(STATEFP != "72", COUNTY != "Yellowstone National Park")

#nhgis_file <- "nhgis0020_ts_nominal_county.csv"   # adjust path if needed
years <- c(1970, 1980, 1990, 2000, 2010, 2020)

# ---- 2. Helpers -----------------------------------------------------------
# Median age from single-year counts (ages 0..100), linear within the year
median_age <- function(counts) {
  cs   <- cumsum(counts)
  half <- cs[length(cs)] / 2
  i    <- which(cs >= half)[1]            # 1-based position = age + 1
  prev <- if (i > 1) cs[i - 1] else 0
  (i - 1) + (half - prev) / counts[i]
}

# Collapse single years into 18 groups: 0-4, ..., 80-84, 85+
to_five <- function(counts) {
  c(sapply(seq(1, 81, 5), function(s) sum(counts[s:(s + 4)])), sum(counts[86:101]))
}

# Index of dissimilarity (0-100) between two age distributions
dissim <- function(a, b) 50 * sum(abs(a / sum(a) - b / sum(b)))

# ---- 3. Compute, census by census -----------------------------------------
results <- lapply(years, function(y) {
  m <- as.matrix(raw[, paste0(a38, y)])
  keep <- complete.cases(m) & rowSums(m) > 0
  m <- m[keep, , drop = FALSE]
  
  total <- rowSums(m)
  p65   <- 100 * rowSums(m[, 66:101]) / total      # ages 65+ are columns 66..101
  sa    <- p65 >= 20
  
  sa_counts    <- colSums(m[sa,  , drop = FALSE])
  other_counts <- colSums(m[!sa, , drop = FALSE])
  all_counts   <- colSums(m)
  
  med <- tibble(
    year       = y,
    group      = c("Super-aged", "Not super-aged", "All counties"),
    n_counties = c(sum(sa), sum(!sa), length(sa)),
    population = c(sum(sa_counts), sum(other_counts), sum(all_counts)),
    median_age = c(median_age(sa_counts), median_age(other_counts), median_age(all_counts))
  )
  d <- tibble(
    year          = y,
    D             = dissim(to_five(sa_counts), to_five(other_counts)),
    n_superaged       = sum(sa),
    pct_counties_sa   = 100 * mean(sa),
    pct_population_sa = 100 * sum(sa_counts) / sum(all_counts)
  )
  # Dissimilarity (segregation) curve: age groups sorted by the ratio of
  # super-aged to other shares; the largest gap from the diagonal equals D
  a5 <- to_five(sa_counts);    p <- a5 / sum(a5)
  b5 <- to_five(other_counts); q <- b5 / sum(b5)
  o  <- order(p / q)
  curve <- tibble(year = y,
                  cum_other = c(0, cumsum(q[o])),
                  cum_super = c(0, cumsum(p[o])))
  
  ages <- c(paste0(seq(0, 80, 5), "-", seq(4, 84, 5)), "85+")
  pyr <- tibble(year  = y,
                age   = factor(rep(ages, 2), levels = ages),
                group = rep(c("Super-aged counties", "Not super-aged counties"), each = 18),
                pct   = c(100 * p, 100 * q))
  
  list(med = med, d = d, curve = curve, pyr = pyr)
})

med <- bind_rows(lapply(results, `[[`, "med")) |>
  mutate(group = factor(group, levels = c("Super-aged", "All counties",
                                          "Not super-aged")))
D   <- bind_rows(lapply(results, `[[`, "d"))
pyr <- bind_rows(lapply(results, `[[`, "pyr")) |>
  filter(year %in% c(1970, 2020)) |>
  mutate(x = if_else(group == "Not super-aged counties", -pct, pct),
         group = factor(group, levels = c("Not super-aged counties", "Super-aged counties")))
curves <- bind_rows(lapply(results, `[[`, "curve")) |>
  left_join(D |> select(year, D), by = "year") |>
  mutate(lab = sprintf("%d (D = %.1f)", year, round(D + 1e-9, 1)))
# check: max gap from the diagonal equals D for each census
print(curves |> group_by(year) |> summarise(D_from_curve = 100 * max(cum_other - cum_super)))

print(med |> select(year, group, median_age) |>
        pivot_wider(names_from = group, values_from = median_age), n = Inf)
print(D, n = Inf)

write_csv(med, "median_age_by_superaged_status_1970_2020.csv")
write_csv(D,   "dissimilarity_superaged_vs_other_1970_2020.csv")

# ---- 4. Figure ------------------------------------------------------------
th <- theme_bw(base_size = 11) +
  theme(plot.title = element_text(face = "bold"),
        panel.grid.minor = element_blank())

# Panel A: share of counties and of population in super-aged counties
shares <- bind_rows(
  D |> transmute(year, share = pct_counties_sa,   what = "Counties"),
  D |> transmute(year, share = pct_population_sa, what = "Population")
)
endpts <- shares |>
  filter(year %in% c(1970, 2020)) |>
  mutate(lab = sprintf("%.1f%%", share),
         ny  = if_else(year == 1970 & what == "Population", -2.2, 2.2))

pA <- ggplot(shares, aes(year, share, colour = what)) +
  geom_line(linewidth = 0.9) +
  geom_point(size = 2) +
  geom_text(data = endpts, aes(y = share + ny, label = lab), size = 3) +
  geom_text(data = filter(shares, year == 2020), aes(x = 2021.5, label = what),
            hjust = 0, size = 3.3) +
  scale_colour_manual(values = c(Counties = "#08306b", Population = "#6baed6"),
                      guide = "none") +
  scale_x_continuous(breaks = years, limits = c(1967, 2027)) +   # room for labels inside the box
  scale_y_continuous(limits = c(-2, 52), breaks = seq(0, 50, 10),
                     labels = function(x) paste0(x, "%")) +
  labs(x = NULL, y = "Share in super-aged counties (20%+ aged 65+)", title = "A") +
  th

pA


# Panel B: median age by group
grp_cols <- c("Super-aged" = "#08306b", "All counties" = "#7f7f7f",
              "Not super-aged" = "#6baed6")
lab <- med |>
  filter(year == 2020) |>
  mutate(y = median_age + case_when(group == "All counties"   ~  0.8,
                                    group == "Not super-aged" ~ -0.8,
                                    TRUE ~ 0))

pB <- ggplot(med, aes(year, median_age, colour = group, linetype = group)) +
  geom_line(linewidth = 0.9) +
  geom_point(size = 2) +
  geom_text(data = lab, aes(x = 2021.5, y = y, label = group),
            hjust = 0, size = 3.3, show.legend = FALSE) +
  scale_colour_manual(values = grp_cols, guide = "none") +
  scale_linetype_manual(values = c("Super-aged" = "solid", "All counties" = "dashed",
                                   "Not super-aged" = "solid"), guide = "none") +
  scale_x_continuous(breaks = years, limits = c(1967, 2038)) +   # room for labels inside the box
  scale_y_continuous(limits = c(25, 50), breaks = seq(25, 50, 5)) +
  labs(x = NULL, y = "Median age (years)", title = "B") +
  th

# Panel C: age pyramids, not super-aged (left) vs super-aged (right)
pC <- ggplot(pyr, aes(x = x, y = age, fill = group)) +
  geom_col(width = 0.85) +
  geom_vline(xintercept = 0, linewidth = 0.3) +
  facet_wrap(~ year) +
  scale_fill_manual(values = c("Not super-aged counties" = "#6baed6",
                               "Super-aged counties" = "#08306b"), name = NULL) +
  scale_x_continuous(limits = c(-11, 11), breaks = c(-10, -5, 0, 5, 10),
                     labels = function(x) abs(x)) +
  labs(x = "Percent of group population", y = "Age", title = "C") +
  th + theme(legend.position = "top",
             # theme_bw frames, but year headers as plain bold text (no grey boxes)
             strip.background = element_blank(),
             strip.text = element_text(face = "bold", size = 11),
             panel.spacing = unit(0.8, "lines"),
             axis.text.y = element_text(size = 7))


# Panel D: index of dissimilarity over time
pD <- ggplot(D, aes(year, D)) +
  geom_line(linewidth = 0.9, colour = "#08306b") +
  geom_point(size = 2, colour = "#08306b") +
  geom_text(aes(label = sprintf("%.1f", round(D + 1e-9, 1))), vjust = -1, size = 3.3) +
  scale_x_continuous(breaks = years) +
  scale_y_continuous(limits = c(0, 25), expand = expansion(mult = c(0, 0.02))) +
  labs(x = NULL, y = "Index of dissimilarity (D)", title = "D") +
  th

# Supplementary: dissimilarity curves (largest gap from the diagonal = D)
pS <- ggplot(curves, aes(cum_other, cum_super, colour = lab)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey50") +
  geom_line(linewidth = 0.9) +
  scale_colour_manual(values = c("#c6dbef", "#9ecae1", "#6baed6",
                                 "#4292c6", "#2171b5", "#08306b"), name = NULL) +
  scale_x_continuous(labels = scales::percent, expand = c(0, 0)) +
  scale_y_continuous(labels = scales::percent, expand = c(0, 0)) +
  coord_fixed() +
  labs(x = "Cumulative share of population, not super-aged counties",
       y = "Cumulative share of population,\nsuper-aged counties") +
  th + theme(legend.position = c(0.3, 0.75), legend.background = element_blank())

pS

p2 <- ggarrange(pA,pB,pC,pD, nrow = 2,ncol=2)    # 2 x 2p

p2

ggsave("Fig2_2x2_1970_2020.png", p2, width = 11, height = 9, dpi = 300)
ggsave("Fig2_2x2_1970_2020.pdf", p2, width = 11, height = 9)
ggsave("FigS_dissimilarity_curves_1970_2020.png", pS, width = 6, height = 5.5, dpi = 300)


##Code for Supplemental and In-Text Figures

# County-level share aged 65+ for every census
cty <- bind_rows(lapply(years, function(y) {
  m <- as.matrix(raw[, paste0(a38, y)])
  keep <- complete.cases(m) & rowSums(m) > 0
  m <- m[keep, , drop = FALSE]
  tibble(year  = y,
         GISJOIN = raw$GISJOIN[keep],
         total = rowSums(m),
         age65 = rowSums(m[, 66:101]),
         pct65 = 100 * age65 / total)
}))

# 5a. Counties, national share, distribution and threshold rank, by census
dist <- cty |>
  group_by(year) |>
  summarise(
    counties        = n(),
    national_pct65  = 100 * sum(age65) / sum(total),
    p10             = quantile(pct65, 0.10),
    p25             = quantile(pct65, 0.25),
    median          = median(pct65),
    p75             = quantile(pct65, 0.75),
    p90             = quantile(pct65, 0.90),
    iqr             = p75 - p25,
    pctile_rank_20  = 100 * mean(pct65 < 20),     # % of counties below 20%
    n_superaged     = sum(pct65 >= 20),
    pct_superaged   = 100 * mean(pct65 >= 20),
    pop_superaged_m = sum(total[pct65 >= 20]) / 1e6,
    pct_pop_superaged = 100 * sum(total[pct65 >= 20]) / sum(total),
    n_exactly_20    = sum(age65 * 100 == total * 20),   # exactly 20.0%
    .groups = "drop")
print(dist, width = Inf)

# 5b. Threshold sensitivity, 2020: 21% instead of 20%
c20 <- filter(cty, year == 2020)
sens <- tibble(
  n_20          = sum(c20$pct65 >= 20),
  n_21          = sum(c20$pct65 >= 21),
  fewer         = n_20 - n_21,
  people_out_m  = sum(c20$total[c20$pct65 >= 20 & c20$pct65 < 21]) / 1e6)
print(sens)

# 5c. Lower cutoffs: 7% ("aged" in 1956 UN report) and 4% ("young")
low <- cty |>
  filter(year %in% c(1970, 2020)) |>
  group_by(year) |>
  summarise(n_below7  = sum(pct65 < 7),
            n_below4  = sum(pct65 < 4),
            pop_below4_m = sum(total[pct65 < 4]) / 1e6,
            .groups = "drop")
print(low)

# 5d. Share of 2020 counties at or above the 1970 90th percentile
p90_1970 <- dist$p90[dist$year == 1970]
above_p90 <- 100 * mean(c20$pct65 >= p90_1970)
cat(sprintf("2020 counties at or above the 1970 P90 (%.1f%%): %.1f%%\n",
            p90_1970, above_p90))

# 5e. Robustness: D from single years of age vs five-year groups
rob <- bind_rows(lapply(years, function(y) {
  m <- as.matrix(raw[, paste0(a38, y)])
  keep <- complete.cases(m) & rowSums(m) > 0
  m <- m[keep, , drop = FALSE]
  sa <- 100 * rowSums(m[, 66:101]) / rowSums(m) >= 20
  a <- colSums(m[sa,  , drop = FALSE])
  b <- colSums(m[!sa, , drop = FALSE])
  tibble(year = y,
         D_single = dissim(a, b),
         D_five   = dissim(to_five(a), to_five(b)),
         diff     = D_single - D_five)
}))
print(rob)
cat(sprintf("Largest absolute difference: %.2f\n", max(abs(rob$diff))))

# 5f. Table S1
medw <- med |>
  select(year, group, median_age) |>
  pivot_wider(names_from = group, values_from = median_age)

tableS1 <- dist |>
  left_join(medw, by = "year") |>
  left_join(select(D, year, D), by = "year") |>
  transmute(
    Census = year,
    Counties = counties,
    `Super-aged counties (n)` = n_superaged,
    `Super-aged counties (%)` = round(pct_superaged, 1),
    `Population in super-aged counties (%)` = round(pct_pop_superaged, 1),
    `National share 65+ (%)` = round(national_pct65, 1),
    `County share 65+, P10 (%)` = round(p10, 1),
    `County share 65+, median (%)` = round(median, 1),
    `County share 65+, P90 (%)` = round(p90, 1),
    `Median age, super-aged` = round(`Super-aged`, 1),
    `Median age, not super-aged` = round(`Not super-aged`, 1),
    `Median age, all` = round(`All counties`, 1),
    `Index of dissimilarity (D)` = round(D, 1))
print(tableS1, width = Inf)
write_csv(tableS1, "TableS1_summary_by_census_1970_2020.csv")