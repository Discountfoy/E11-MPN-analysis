
# ============================================================
# 1. Load packages
# ============================================================

library(readxl)
library(dplyr)
library(tidyr)
library(readr)
library(stringr)
library(MPN)
library(writexl)

# ============================================================
# 2. Read Excel file
# ============================================================

file_name <- file.choose()

data <- read_excel(
  file_name,
  sheet = 1
)


# ============================================================
# 3. Define dilution scheme
# ============================================================

# 20 uL transferred into 180 uL medium
# Each transfer produces a 1:10 dilution

tubes_dilution <- data.frame(
  dilution_level = c("dil.1", "dil.2", "dil.3", "dil.4"),
  inoculum_amount = c(0.02, 0.002, 0.0002, 0.00002),
  tubes_number = c(5, 5, 5, 5)
)

# Total volume per well (mL)
well_volume_ml <- 0.2


# ============================================================
# 4. Clean and organize data
# ============================================================

cleaned_dat <- data %>%
  
  # Extract sample information
  extract(
    Sample,
    into = c("Sample_type", "Community", "Time", "Replicate"),
    regex = "^(S_)?([A-Za-z]+)_(t[0-9]+)(?:_([0-9]+))?$",
    remove = FALSE
  ) %>%
  
  # Identify sterile and regular samples
  mutate(
    Sample_type = if_else(
      is.na(Sample_type),
      "Regular",
      "Sterile"
    ),
    
    # Convert dilution values to integers
    across(starts_with("dil."), as.integer),
    
    # Convert initial dilution to numeric
    dil.start = as.numeric(dil.start)
  )


# Check that all samples have been correctly identified
print(
  cleaned_dat %>%
    select(Sample, Sample_type, Community, Time, Replicate)
)


# ============================================================
# 5. Calculate MPN values
# ============================================================

mpn_calc <- cleaned_dat %>%
  
  # Remove initial dilution column
  select(-dil.start) %>%
  
  # Convert dilution columns into long format
  pivot_longer(
    cols = all_of(tubes_dilution$dilution_level),
    names_to = "dilution_level",
    values_to = "positives"
  ) %>%
  
  # Add dilution information
  inner_join(
    tubes_dilution,
    by = "dilution_level"
  ) %>%
  
  # Calculate MPN independently for each sample
  group_by(Sample) %>%
  
  summarize(
    as_tibble(
      mpn(
        positive = positives,
        tubes = tubes_number,
        amount = inoculum_amount
      )
    ),
    .groups = "drop"
  )


# ============================================================
# 6. Calculate virus concentrations
# ============================================================

conc_dat <- cleaned_dat %>%
  
  inner_join(
    mpn_calc,
    by = "Sample"
  ) %>%
  
  mutate(
    
    # Correct for initial dilution
    LogConc = log10(MPN_adj * 10^(-dil.start)),
    
    # MPN per well
    MPNCU_well = 10^LogConc,
    
    # MPN per mL
    MPNCU_ml = MPNCU_well / well_volume_ml
    
  )


# ============================================================
# 7. Prepare final output
# ============================================================

analysis_ready_dat <- conc_dat %>%
  
  select(
    Sample,
    Sample_type,
    Community,
    Time,
    Replicate,
    dil.start,
    starts_with("dil."),
    any_of(c("var_log", "RI")),
    LogConc,
    MPNCU_well,
    MPNCU_ml
  )


# ============================================================
# 8. Export results
# ============================================================

write_csv(
  analysis_ready_dat,
  "09.11_virus_MPN_results.csv"
)


# ============================================================
# 9. Display results
# ============================================================

print(analysis_ready_dat)


# ============================================================
# 8. Export results to Excel and CSV
# ============================================================

# Create output paths in the same folder as the input Excel file

output_folder <- dirname(file_name)

# Excel output
write_xlsx(
  analysis_ready_dat,
  path = file.path(output_folder, "09.11_virus_MPN_results.xlsx")
)

# CSV output
write_csv(
  analysis_ready_dat,
  file = file.path(output_folder, "09.11_virus_MPN_results.csv")
)

# Display results
print(analysis_ready_dat)

cat("Files successfully saved in:", output_folder)




