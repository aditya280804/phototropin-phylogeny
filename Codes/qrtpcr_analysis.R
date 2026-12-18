# =============================================================================
# qPCR analysis pipeline for QuantStudio exports
#
# Reads the "Sample Setup", "Amplification Data", and "Results" sheets of the
# instrument's exported .xlsx workbook, and produces:
#   1. Amplification plots (Delta Rn vs Cycle), linear and log-y, per target
#   2. Ct bar plots (mean +/- SD, with individual replicate points) per target
#   3. log2 fold-change bar plots (delta-delta-Ct method) relative to a
#      reference sample, with 95% CI error bars taken from RQ Min/Max
#   4. A QC check that flags any amplification in no-template controls (NC)
#
# All plots are written to a single PDF. ddCt and fold-change tables are also
# written out as CSVs for use in the report appendix.
#
# Sheet names and header-skip counts are hardcoded per your instrument's
# export format. If you run this on a different plate/experiment, only the
# CONFIG block below should need to change.
# =============================================================================

## ---- 0. Packages -----------------------------------------------------------

required_pkgs <- c("readxl", "dplyr", "tidyr", "stringr", "ggplot2", "scales")
invisible(lapply(required_pkgs, function(p) {
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
  library(p, character.only = TRUE)
}))

## ---- 1. CONFIG --------------------------------------------------------------
## Edit these for each run.

qpcr_file           <- "/home/aditya/Work/Suneel_optogenetics/Results/2026-07-25_ADITYA.xlsx"   # path to the exported workbook
sheet_sample_setup   <- "Sample Setup"
sheet_amp_data       <- "Amplification Data"
sheet_results        <- "Results"

skip_sample_setup    <- 45   # header rows to skip before the real table starts
skip_amp_data        <- 45
skip_results         <- 45

endogenous_control   <- "ACTIN"   # housekeeping gene target name
reference_sample     <- "-FT"     # sample the fold changes are relative to
ntc_label            <- "NC"      # sample name used for no-template controls

output_pdf           <- "qPCR_report.pdf"
output_ddct_csv       <- "ddCt_manual_calc.csv"
output_fc_csv         <- "log2FC_table.csv"

## ---- 2. Read + clean sheets -------------------------------------------------

sample_setup <- read_excel(qpcr_file, sheet = sheet_sample_setup,
                           skip = skip_sample_setup) %>%
  select(Well, `Well Position`, `Sample Name`, `Target Name`) %>%
  filter(!is.na(`Sample Name`))

amp_data <- read_excel(qpcr_file, sheet = sheet_amp_data,
                       skip = skip_amp_data) %>%
  filter(!is.na(`Target Name`)) %>%
  mutate(
    Cycle     = as.integer(Cycle),
    Rn        = as.numeric(Rn),
    `Delta Rn` = as.numeric(`Delta Rn`)
  ) %>%
  # Amplification Data has no Sample Name column - pull it in from Sample Setup
  left_join(sample_setup %>% select(Well, `Sample Name`), by = "Well")

results <- read_excel(qpcr_file, sheet = sheet_results,
                      skip = skip_results) %>%
  filter(!is.na(`Target Name`)) %>%
  mutate(
    CT         = suppressWarnings(as.numeric(CT)),          # "Undetermined" -> NA
    `Ct Mean`  = suppressWarnings(as.numeric(`Ct Mean`)),
    `Ct SD`    = suppressWarnings(as.numeric(`Ct SD`)),
    RQ         = suppressWarnings(as.numeric(RQ)),
    `RQ Min`   = suppressWarnings(as.numeric(`RQ Min`)),
    `RQ Max`   = suppressWarnings(as.numeric(`RQ Max`))
  )

## ---- 3. QC: flag amplification in no-template controls ---------------------

ntc_flag <- results %>%
  filter(`Sample Name` == ntc_label, !is.na(CT))

if (nrow(ntc_flag) > 0) {
  message("WARNING: detectable Ct in a no-template control well - check for contamination or a plate artifact:")
  print(ntc_flag %>% select(`Well Position`, `Target Name`, CT, `Amp Status`))
}

## ---- 4. Amplification plots -------------------------------------------------

amp_plot_linear <- ggplot(amp_data,
                          aes(x = Cycle, y = `Delta Rn`,
                              color = `Sample Name`, group = Well)) +
  geom_hline(yintercept = 0, color = "grey70", linewidth = 0.3) +
  geom_line(linewidth = 0.8) +
  facet_wrap(~ `Target Name`, scales = "free_y") +
  labs(title = "qPCR Amplification Plots (linear scale)",
       x = "Cycle", y = expression(Delta*Rn), color = "Sample") +
  theme_bw(base_size = 12) +
  theme(legend.position = "bottom")

amp_plot_log <- ggplot(amp_data,
                       aes(x = Cycle, y = `Delta Rn`,
                           color = `Sample Name`, group = Well)) +
  geom_line(linewidth = 0.8) +
  scale_y_continuous(trans = scales::pseudo_log_trans(base = 10)) +
  facet_wrap(~ `Target Name`, scales = "free_y") +
  labs(title = "qPCR Amplification Plots (pseudo-log scale)",
       x = "Cycle", y = expression(Delta*Rn~"(pseudo-log)"), color = "Sample") +
  theme_bw(base_size = 12) +
  theme(legend.position = "bottom")

## ---- 5. Ct bar plots (mean +/- SD with replicate points) -------------------

ct_summary <- results %>%
  distinct(`Sample Name`, `Target Name`, `Ct Mean`, `Ct SD`)

ct_plot <- ggplot() +
  geom_col(data = ct_summary,
           aes(x = `Sample Name`, y = `Ct Mean`, fill = `Sample Name`),
           width = 0.6) +
  geom_errorbar(data = ct_summary,
                aes(x = `Sample Name`,
                    ymin = `Ct Mean` - `Ct SD`, ymax = `Ct Mean` + `Ct SD`),
                width = 0.15) +
  geom_jitter(data = results,
              aes(x = `Sample Name`, y = CT),
              width = 0.08, size = 1.6, alpha = 0.8) +
  facet_wrap(~ `Target Name`) +
  labs(title = "Ct values by sample", x = NULL, y = "Ct") +
  theme_bw(base_size = 12) +
  theme(legend.position = "none")

## ---- 6. Manual delta-delta-Ct calculation (sanity check + report method) ---
## Recomputes fold change from Ct Mean values only, independent of the
## instrument's own RQ column. Useful for the methods section, and to confirm
## the built-in RQ was computed the way you think it was.
print(results)
compute_ddct <- function(results_df, endogenous_control, reference_sample) {
  ct_means <- results_df %>%
    distinct(`Sample Name`, `Target Name`, `Ct Mean`)
  
  actin_ct <- ct_means %>%
    filter(`Target Name` == endogenous_control) %>%
    select(`Sample Name`, actin_ct = `Ct Mean`)
  
  target_ct <- ct_means %>%
    filter(`Target Name` != endogenous_control) %>%
    left_join(actin_ct, by = "Sample Name") %>%
    mutate(delta_ct = `Ct Mean` - actin_ct)
  
  ref_delta_ct <- target_ct %>%
    filter(`Sample Name` == reference_sample) %>%
    select(`Target Name`, ref_delta_ct = delta_ct)
  print(target_ct)
  print(reference_sample)
  
  target_ct %>%
    left_join(ref_delta_ct, by = "Target Name") %>%
    mutate(
      delta_delta_ct = delta_ct - ref_delta_ct,
      RQ_manual       = 2^(-delta_delta_ct),
      log2FC_manual   = -delta_delta_ct
    )
}

ddct_table <- compute_ddct(results, endogenous_control, reference_sample)
write.csv(ddct_table, output_ddct_csv, row.names = FALSE)

## Cross-check against the instrument's own RQ, where available
check_table <- results %>%
  filter(`Target Name` != endogenous_control) %>%
  distinct(`Sample Name`, `Target Name`, RQ) %>%
  left_join(ddct_table %>% select(`Sample Name`, `Target Name`, RQ_manual),
            by = c("Sample Name", "Target Name"))
message("Instrument RQ vs. manually recomputed RQ (should closely agree):")
print(check_table)

## ---- 7. log2 fold-change plot (uses instrument RQ + RQ Min/Max as 95% CI) --

fc_table <- results %>%
  filter(`Target Name` != endogenous_control, !is.na(RQ)) %>%
  distinct(`Sample Name`, `Target Name`, RQ, `RQ Min`, `RQ Max`) %>%
  mutate(
    log2FC     = log2(RQ),
    log2FC_min = log2(`RQ Min`),
    log2FC_max = log2(`RQ Max`)
  )
write.csv(fc_table, output_fc_csv, row.names = FALSE)

fc_plot <- ggplot(fc_table, aes(x = `Sample Name`, y = log2FC, fill = `Sample Name`)) +
  geom_col(width = 0.6) +
  geom_errorbar(aes(ymin = log2FC_min, ymax = log2FC_max), width = 0.15) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey40") +
  facet_wrap(~ `Target Name`) +
  labs(title = paste0("log2 fold change relative to ", reference_sample,
                      " (normalized to ", endogenous_control, ")"),
       x = NULL, y = "log2(Fold Change)") +
  theme_bw(base_size = 12) +
  theme(legend.position = "none")

## ---- 8. Write everything to a single PDF ------------------------------------

pdf(output_pdf, width = 10, height = 7)
print(amp_plot_linear)
print(amp_plot_log)
print(ct_plot)
print(fc_plot)
dev.off()

message("Done. Wrote: ", output_pdf, ", ", output_ddct_csv, ", ", output_fc_csv)
