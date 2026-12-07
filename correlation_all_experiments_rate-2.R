library(readxl)
library(dplyr)
library(tidyr)
library(ggplot2)
library(ggrepel)

############################################
# SELECT FILES (6 popups, in this order)
############################################

message("1/6: 26.10 FLUORESCENCE file");  fluor_2610 <- file.choose()
message("2/6: 26.10 VIRUS file");         virus_2610 <- file.choose()
message("3/6: 02.11 FLUORESCENCE file");  fluor_0211 <- file.choose()
message("4/6: 02.11 VIRUS file");         virus_0211 <- file.choose()
message("5/6: 09.11 FLUORESCENCE file");  fluor_0911 <- file.choose()
message("6/6: 09.11 VIRUS file");         virus_0911 <- file.choose()

############################################
# SETTINGS
############################################

# TRUE = subtract the sterile control (same source, same timepoint) from each
# non-sterile well before calculating the AMC release rate
subtract_sterile <- TRUE

############################################
# CALIBRATION: FLUORESCENCE -> AMC (uM)
############################################

# (previous version for this script, lake water: (fluor - 148.28) / 4024.94)
fluor_to_AMC <- function(fluor) {
  (fluor - 114.83) / 3501.52
}

############################################
# FUNCTION: AMC release rate (uM/h) + VIRUS LOG REDUCTION
# for ONE experiment (same processing as the single-experiment scripts)
############################################

process_experiment <- function(fluor_file, virus_file, experiment,
                               sites, first_row, row_step, first_col,
                               remove_cham_rep3 = FALSE) {
  
  ## ---- virus ----
  virus <- read_excel(virus_file) %>%
    mutate(
      MPNCU_ml = as.numeric(gsub(",", ".", as.character(MPNCU_ml))),
      Community = case_when(
        toupper(Community) %in% c("CSS", "CCS")    ~ "CSS",
        toupper(Community) == "CHAM"               ~ "Cham",
        toupper(Community) == "AIRE"               ~ "Aire",
        toupper(Community) %in% c("ALPI", "ALPINE") ~ "Alpine",
        TRUE                                       ~ Community
      ),
      Sample_type = ifelse(tolower(Sample_type) == "sterile",
                           "Sterile", "Non-sterile"),
      Replicate = ifelse(Sample_type == "Sterile", 1, as.numeric(Replicate)),
      Time = tolower(Time)
    )
  
  virus_inact <- virus %>%
    select(Sample_type, Community, Replicate, Time, MPNCU_ml) %>%
    pivot_wider(names_from = Time, values_from = MPNCU_ml) %>%
    mutate(LogReduction = log10(t6 / t1))
  
  ## ---- peptide ----
  raw <- read_excel(fluor_file, col_names = FALSE)
  
  time_names <- paste0("T", seq_along(experiment$times))
  last_tp    <- tail(time_names, 1)
  
  peptide <- bind_rows(lapply(seq_along(time_names), function(i) {
    start <- first_row + row_step * (i - 1)
    tmp <- raw %>%
      slice(start:(start + length(sites) - 1)) %>%
      select(first_col:(first_col + 4))
    colnames(tmp) <- c("Rep1", "Rep2", "Rep3", "PosCtrl", "Sterile")
    tmp$Community <- sites
    tmp$Timepoint <- time_names[i]
    tmp
  }))
  
  peptide_long <- peptide %>%
    mutate(across(c(Rep1, Rep2, Rep3, PosCtrl, Sterile), as.numeric)) %>%
    pivot_longer(
      cols = c(Rep1, Rep2, Rep3, Sterile),
      names_to = "Well", values_to = "Fluorescence"
    ) %>%
    mutate(
      Sample_type = ifelse(Well == "Sterile", "Sterile", "Non-sterile"),
      Replicate = case_when(
        Well == "Rep1" ~ 1, Well == "Rep2" ~ 2,
        Well == "Rep3" ~ 3, Well == "Sterile" ~ 1
      ),
      AMC_uM = fluor_to_AMC(Fluorescence)
    )
  
  ## ---- remove Cham replicate 3 (sampling error) ----
  if (remove_cham_rep3) {
    peptide_long <- peptide_long %>%
      filter(!(Community == "Cham" & Sample_type == "Non-sterile" & Replicate == 3))
    virus_inact <- virus_inact %>%
      filter(!(Community == "Cham" & Sample_type == "Non-sterile" & Replicate == 3))
  }
  
  ## ---- AMC release rate (uM/h) vs virus log reduction ----
  # hours since T1, from this experiment's sampling times
  time_table <- tibble(
    Timepoint = time_names,
    Hours = as.numeric(difftime(experiment$times, experiment$times[1],
                                units = "hours"))
  )
  
  # sterile control (single well per source) at each timepoint
  sterile_ref <- peptide_long %>%
    filter(Sample_type == "Sterile") %>%
    select(Community, Timepoint, AMC_sterile = AMC_uM)
  
  # slope of (sterile-corrected) AMC vs time, one value per replicate well
  peptide_rate <- peptide_long %>%
    filter(Sample_type == "Non-sterile") %>%
    left_join(sterile_ref, by = c("Community", "Timepoint")) %>%
    left_join(time_table, by = "Timepoint") %>%
    mutate(AMC_net = if (subtract_sterile) AMC_uM - AMC_sterile else AMC_uM) %>%
    group_by(Community, Sample_type, Replicate) %>%
    summarise(
      AMC_rate = unname(coef(lm(AMC_net ~ Hours))[2]),
      .groups = "drop"
    )
  
  virus_join <- virus_inact %>%
    select(Community, Sample_type, Replicate, LogReduction)
  
  left_join(peptide_rate, virus_join,
            by = c("Community", "Sample_type", "Replicate")) %>%
    filter(Sample_type == "Non-sterile") %>%
    select(Community, Replicate, AMC_rate, LogReduction) %>%
    mutate(Experiment = experiment$label)
}

############################################
# EXPERIMENTS (sampling times + file layout)
############################################

exp_2610 <- list(
  label = "26.10",
  times = as.POSIXct(c("2026-10-26 11:35", "2026-10-27 13:40", "2026-10-28 14:25",
                       "2026-10-29 09:40", "2026-10-29 13:45"), tz = "UTC")
)

exp_0211 <- list(
  label = "02.11",
  times = as.POSIXct(c("2026-11-02 10:20", "2026-11-02 15:35", "2026-11-03 13:35",
                       "2026-11-04 13:35", "2026-11-05 09:00", "2026-11-05 13:45"),
                     tz = "UTC")
)

exp_0911 <- list(
  label = "09.11",
  times = as.POSIXct(c("2026-11-09 10:20", "2026-11-09 16:00", "2026-11-10 13:45",
                       "2026-11-11 13:50", "2026-11-12 09:50", "2026-11-12 15:15"),
                     tz = "UTC")
)

d_2610 <- process_experiment(
  fluor_2610, virus_2610, exp_2610,
  sites = c("CSS", "Aire", "Cham"),
  first_row = 2, row_step = 10, first_col = 2,
  remove_cham_rep3 = TRUE
)

d_0211 <- process_experiment(
  fluor_0211, virus_0211, exp_0211,
  sites = c("CSS", "Cham", "Alpine"),
  first_row = 2, row_step = 10, first_col = 9
)

d_0911 <- process_experiment(
  fluor_0911, virus_0911, exp_0911,
  sites = c("CSS", "Cham"),
  first_row = 8, row_step = 10, first_col = 2
)

############################################
# MERGE + FINAL GRAPH
############################################

all_data <- bind_rows(d_2610, d_0211, d_0911) %>%
  mutate(
    Community  = recode(Community, "Alpine" = "Lioson"),   # label shown in the legend
    Community  = factor(Community, levels = c("CSS", "Cham", "Aire", "Lioson")),
    Experiment = factor(Experiment, levels = c("26.10", "02.11", "09.11"))
  )

print(all_data)   # check: no NA, right number of points per sample

community_colours <- c("CSS" = "blue", "Cham" = "green3",
                       "Aire" = "red", "Lioson" = "purple")

# 26.10 = triangle, 02.11 = square, 09.11 = x
experiment_shapes <- c("26.10" = 17, "02.11" = 15, "09.11" = 4)

p_all <- ggplot(all_data, aes(x = AMC_rate, y = LogReduction,
                              colour = Community, shape = Experiment)) +
  geom_point(size = 5, stroke = 1.5) +
  scale_colour_manual(values = community_colours, drop = TRUE) +
  scale_shape_manual(values = experiment_shapes) +
  coord_cartesian(ylim = c(-3.5, NA)) +
  guides(
    colour = guide_legend(title = "Sample", order = 1,
                          override.aes = list(shape = 15, size = 4)),
    shape  = guide_legend(title = "Experiment", order = 2,
                          override.aes = list(colour = "grey30", size = 4))
  ) +
  theme_bw(base_size = 16) +
  theme(plot.title = element_text(hjust = 0.5)) +
  labs(
    title = "Correlation between E11 inactivation and AMC release",
    x = expression("AMC release rate (\u00b5M/h)"),
    y = expression(log[10]("[E11]"[t_final] / "[E11]"[t0]))
  )

print(p_all)
