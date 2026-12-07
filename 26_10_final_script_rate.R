library(readxl)
library(dplyr)
library(tidyr)
library(ggplot2)
library(ggrepel)
library(patchwork)

############################################
# SELECT FILES
############################################

fluor_file <- file.choose()   # 1st popup: FLUORESCENCE file
virus_file <- file.choose()   # 2nd popup: VIRUS file

############################################
# SETTINGS (change these for each experiment)
############################################

# Order of the samples = order of the rows A, B, C in the fluorescence file
sites       <- c("CSS", "Aire", "Cham")
exp_dates   <- "26.10-29.10.2026"           # used in the titles

# Fluorescence file layout (Excel row numbers / column numbers)
first_row   <- 2     # row of the first sample (A) of the 1st timepoint
row_step    <- 10    # distance between two timepoint blocks
first_col   <- 2     # column of Rep1 (B); Rep2, Rep3, PosCtrl, Sterile follow

# Replicate removed because of a sampling error (Cham, 3rd replicate = C3)
# TRUE = also remove it from the virus data
remove_cham_rep3_virus <- TRUE

# Graph 2: TRUE = subtract the sterile control (same source, same timepoint)
# from each non-sterile well before calculating the AMC release rate
subtract_sterile <- TRUE

############################################
# CALIBRATION: FLUORESCENCE -> AMC (uM)
############################################

fluor_to_AMC <- function(fluor) {
  (fluor - 114.83) / 3501.52
}

############################################
# SAMPLING TIMES -> HOURS SINCE T1
############################################

sampling_times <- as.POSIXct(
  c("2026-10-26 11:35",   # T1
    "2026-10-27 13:40",   # T2
    "2026-10-28 14:25",   # T3
    "2026-10-29 09:40",   # T4
    "2026-10-29 13:45"),  # T5 (last timepoint)
  tz = "UTC"
)

time_names <- c("T1", "T2", "T3", "T4", "T5")
last_tp    <- tail(time_names, 1)   # last timepoint = "t6" of the virus file

time_table <- tibble(
  Timepoint = time_names,
  Hours = as.numeric(difftime(sampling_times, sampling_times[1], units = "hours"))
)

x_scale <- scale_x_continuous(
  breaks = time_table$Hours,
  labels = round(time_table$Hours)
)

############################################
# VIRUS DATA
############################################

virus <- read_excel(virus_file)

virus <- virus %>%
  mutate(
    MPNCU_ml = as.numeric(gsub(",", ".", as.character(MPNCU_ml))),
    
    # Fix typo "CCS" -> "CSS" and harmonise names
    Community = case_when(
      toupper(Community) %in% c("CSS", "CCS") ~ "CSS",
      toupper(Community) == "CHAM"            ~ "Cham",
      toupper(Community) == "AIRE"            ~ "Aire",
      TRUE                                    ~ Community
    ),
    
    # Harmonise "Non-Sterile" / "Non-sterile" / "Sterile"
    Sample_type = ifelse(tolower(Sample_type) == "sterile",
                         "Sterile", "Non-sterile"),
    
    # Sterile has a single sample -> replicate = 1
    Replicate = ifelse(Sample_type == "Sterile", 1, as.numeric(Replicate)),
    
    Time = tolower(Time)
  )

# log10(C/C0) = log10(t6/t1): goes DOWN when inactivation increases
virus_inact <- virus %>%
  select(Sample_type, Community, Replicate, Time, MPNCU_ml) %>%
  pivot_wider(names_from = Time, values_from = MPNCU_ml) %>%
  mutate(LogReduction = log10(t6 / t1))

# Remove Cham replicate 3 (sampling error)
if (remove_cham_rep3_virus) {
  virus_inact <- virus_inact %>%
    filter(!(Community == "Cham" & Sample_type == "Non-sterile" & Replicate == 3))
}

############################################
# PEPTIDE DATA
############################################

raw <- read_excel(fluor_file, col_names = FALSE)

# Each timepoint block: 3 rows (1st = CSS, 2nd = Aire, 3rd = Cham)
blocks <- lapply(seq_along(time_names) - 1, function(k) {
  start <- first_row + row_step * k
  c(start, start + length(sites) - 1)
})

############################################
# EXTRACT FLUORESCENCE DATA
############################################

peptide_list <- list()

for (i in seq_along(blocks)) {
  
  rows <- blocks[[i]]
  
  tmp <- raw %>%
    slice(rows[1]:rows[2]) %>%
    select(first_col:(first_col + 4))   # Rep1, Rep2, Rep3, PosCtrl, Sterile
  
  colnames(tmp) <- c("Rep1", "Rep2", "Rep3", "PosCtrl", "Sterile")
  
  tmp$Community <- sites
  tmp$Timepoint <- time_names[i]
  
  peptide_list[[i]] <- tmp
}

peptide <- bind_rows(peptide_list)

############################################
# LONG FORMAT + CONVERSION TO AMC
############################################

peptide_long <- peptide %>%
  mutate(across(c(Rep1, Rep2, Rep3, PosCtrl, Sterile), as.numeric)) %>%
  pivot_longer(
    cols = c(Rep1, Rep2, Rep3, Sterile),
    names_to = "Well",
    values_to = "Fluorescence"
  ) %>%
  mutate(
    Sample_type = ifelse(Well == "Sterile", "Sterile", "Non-sterile"),
    Replicate = case_when(
      Well == "Rep1" ~ 1,
      Well == "Rep2" ~ 2,
      Well == "Rep3" ~ 3,
      Well == "Sterile" ~ 1
    ),
    AMC_uM = fluor_to_AMC(Fluorescence)
  ) %>%
  left_join(time_table, by = "Timepoint") %>%
  # Remove Cham replicate 3 (sampling error, position C3 in the Excel file)
  filter(!(Community == "Cham" & Sample_type == "Non-sterile" & Replicate == 3))

############################################
# GRAPH 1: PEPTIDE DECAY AND VIRUS INACTIVATION (2 SEPARATE GRAPHS)
############################################

peptide_time <- peptide_long %>%
  group_by(Community, Sample_type, Timepoint, Hours) %>%
  summarise(
    Mean_AMC = mean(AMC_uM, na.rm = TRUE),
    SD_AMC   = sd(AMC_uM, na.rm = TRUE),
    .groups = "drop"
  )

virus_time <- virus_inact %>%
  group_by(Community, Sample_type) %>%
  summarise(
    Mean_LogC = mean(LogReduction, na.rm = TRUE),
    SD_LogC   = sd(LogReduction, na.rm = TRUE),
    .groups = "drop"
  )

# Virus measured only at start (T1 = 0 by definition) and end (last timepoint)
virus_plot <- bind_rows(
  virus_time %>% mutate(Timepoint = "T1", Mean_LogC = 0, SD_LogC = NA_real_),
  virus_time %>% mutate(Timepoint = last_tp)
) %>%
  left_join(time_table, by = "Timepoint")

# Peptide y-axis: upper limit = 0.5
pep_ymin <- min(0, peptide_time$Mean_AMC - peptide_time$SD_AMC, na.rm = TRUE)
pep_ylim <- c(pep_ymin, 0.5)

# Virus y-axis: lower limit = -3.5
vir_ymax <- max(0, virus_plot$Mean_LogC + virus_plot$SD_LogC, na.rm = TRUE)
vir_ylim <- c(-3.5, vir_ymax)

point_colour <- "#1D3557"
shape_values <- c("Non-sterile" = 16, "Sterile" = 17)

make_peptide <- function(site) {
  ggplot(
    subset(peptide_time, Community == site),
    aes(x = Hours, y = Mean_AMC, shape = Sample_type)
  ) +
    geom_errorbar(
      aes(ymin = Mean_AMC - SD_AMC, ymax = Mean_AMC + SD_AMC),
      width = 1.5, colour = point_colour, na.rm = TRUE
    ) +
    geom_point(size = 4, colour = point_colour) +
    scale_shape_manual(values = shape_values) +
    x_scale +
    coord_cartesian(ylim = pep_ylim) +
    theme_bw(base_size = 14) +
    labs(
      title = site,
      x = "Time (hours)",
      y = "AMC concentration (\u00b5M)",
      shape = "Treatment"
    )
}

make_virus <- function(site) {
  ggplot(
    subset(virus_plot, Community == site),
    aes(x = Hours, y = Mean_LogC, shape = Sample_type)
  ) +
    geom_errorbar(
      aes(ymin = Mean_LogC - SD_LogC, ymax = Mean_LogC + SD_LogC),
      width = 1.5, colour = point_colour, na.rm = TRUE
    ) +
    geom_point(size = 4, colour = point_colour) +
    scale_shape_manual(values = shape_values) +
    x_scale +
    coord_cartesian(ylim = vir_ylim) +
    theme_bw(base_size = 14) +
    labs(
      title = site,
      x = "Time (hours)",
      y = expression(log[10](C/C[0])),
      shape = "Treatment"
    )
}

# Graph 1a: peptide decay (one panel per site)
p1_peptide <- wrap_plots(lapply(sites, make_peptide), nrow = 1) +
  plot_layout(guides = "collect") +
  plot_annotation(
    title = paste0("20uM Peptide decay in Lake water (CSS), Aire and Chamberonne - ", exp_dates),
    theme = theme(plot.title = element_text(size = 15, face = "bold", hjust = 0.5))
  )

# Graph 1b: virus inactivation (one panel per site)
p1_virus <- wrap_plots(lapply(sites, make_virus), nrow = 1) +
  plot_layout(guides = "collect") +
  plot_annotation(
    title = paste0("E11 inactivation in Lake water (CSS), Aire and Chamberonne - ", exp_dates),
    theme = theme(plot.title = element_text(size = 15, face = "bold", hjust = 0.5))
  )

print(p1_peptide)
print(p1_virus)

############################################
# GRAPH 2: AMC release rate (uM/h) vs VIRUS INACTIVATION
############################################

# Sterile control (single well per source) at each timepoint
sterile_ref <- peptide_long %>%
  filter(Sample_type == "Sterile") %>%
  select(Community, Timepoint, AMC_sterile = AMC_uM)

# Non-sterile wells: AMC (uM), minus the sterile control if requested
peptide_net <- peptide_long %>%
  filter(Sample_type == "Non-sterile") %>%
  left_join(sterile_ref, by = c("Community", "Timepoint")) %>%
  mutate(AMC_net = if (subtract_sterile) AMC_uM - AMC_sterile else AMC_uM)

# AMC release rate (uM/h) = slope of AMC vs time (linear regression, all
# timepoints), one value per replicate well
peptide_rate <- peptide_net %>%
  group_by(Community, Sample_type, Replicate) %>%
  summarise(
    AMC_rate = unname(coef(lm(AMC_net ~ Hours))[2]),
    .groups = "drop"
  )

virus_join <- virus_inact %>%
  select(Community, Sample_type, Replicate, LogReduction)

combined_ns <- left_join(
  peptide_rate, virus_join,
  by = c("Community", "Sample_type", "Replicate")
) %>%
  filter(Sample_type == "Non-sterile")

print(combined_ns)   # check: CSS, Aire and Cham, no NA (Cham has 2 replicates)

community_colours <- c("CSS" = "blue", "Cham" = "green3", "Aire" = "red")

p2 <- ggplot(combined_ns, aes(x = AMC_rate, y = LogReduction)) +
  geom_point(aes(colour = Community), shape = 15, size = 5) +
  geom_text_repel(
    aes(label = Community, colour = Community),
    size = 5, show.legend = FALSE
  ) +
  scale_colour_manual(values = community_colours) +
  coord_cartesian(ylim = c(-3.5, NA)) +
  theme_bw(base_size = 16) +
  theme(plot.title = element_text(hjust = 0.5)) +
  labs(
    title = paste0("Correlation between E11 inactivation and AMC release - ", exp_dates),
    x = expression("AMC release rate (\u00b5M/h)"),
    y = expression(log[10]("C"[t5] / "C"[t0]))
  )

print(p2)
