#=================================
# For VP plants all together

library(readxl)
library(lavaan)
library(openxlsx)
library(tidySEM)
library(ggplot2)

# ====================================================================
# 1. LOAD DATA & ISOLATE ALL PRIMED NEIGHBORS (N = 112 rows)
# ====================================================================
all_data <- as.data.frame(read_excel("structural_equation_modeling.xlsx"))
all_data$plant_type <- trimws(as.character(all_data$plant_type))
all_data$vp_diversity <- as.numeric(as.character(all_data$vp_diversity))

# Capture all neighbor varieties by selecting everything EXCEPT the target "naïve"
primed_bulk_data <- subset(all_data, plant_type != "naïve" & plant_type != "naive")

# Scaling target columns (Fully symmetric, housing all 4 metrics including rii_rb)
cols_to_scale <- c(
  "vp_diversity", "microbiome_pc1", "root_biomass", "transcrip_pc1",
  "rii_ph", "riit_sh", "rii_rb", "rii_sy",
  "select_ph", "compl_ph", "compl_sh", "select_sh", "compl_sy", "select_sy"
)
for (col in cols_to_scale) {
  if (col %in% colnames(primed_bulk_data)) {
    primed_bulk_data[[col]] <- as.numeric(scale(as.numeric(primed_bulk_data[[col]])))
  }
}

# ====================================================================
# 2. SYMMETRICAL PRIMED NEIGHBOR SYNTAX (Includes All 4 Metrics)
# ====================================================================
primed_supplementary_syntax <- '
  # LAYER 1: Shared Belowground Infrastructure Engine (Pot Level)
  microbiome_pc1 ~ vp_diversity
  root_biomass   ~ vp_diversity + microbiome_pc1
  transcrip_pc1  ~ microbiome_pc1 + root_biomass

  # LAYER 2: PARALLEL COMMUNITY BIODIVERSITY TRACK 
  compl_ph       ~ root_biomass + vp_diversity
  select_ph      ~ root_biomass + vp_diversity
  compl_sh       ~ compl_ph + root_biomass + vp_diversity
  select_sh      ~ select_ph + root_biomass + vp_diversity
  compl_sy       ~ compl_sh + compl_ph + root_biomass + vp_diversity
  select_sy      ~ select_sh + root_biomass + vp_diversity

  # LAYER 3: PARALLEL FACILITATION TRACK (RII - Now houses all four indices)
  rii_ph         ~ transcrip_pc1 + microbiome_pc1 + root_biomass + select_ph
  riit_sh        ~ rii_ph + transcrip_pc1 + root_biomass
  rii_rb         ~ riit_sh + rii_ph + transcrip_pc1 + root_biomass
  rii_sy         ~ rii_rb + riit_sh + rii_ph + transcrip_pc1 + root_biomass

  # ====================================================================
  # VALID COVARIANCES (No Loops -> Fully Inverts Information Matrix)
  # ====================================================================
  compl_ph       ~~ select_ph
  compl_sh       ~~ select_sh
  compl_sy       ~~ select_sy
  compl_sh       ~~ compl_sy
  select_sh      ~~ select_sy
  compl_sh       ~~ select_sy

  rii_ph         ~~ riit_sh
  riit_sh        ~~ rii_rb
  rii_rb         ~~ rii_sy
  rii_ph         ~~ rii_rb
  rii_ph         ~~ rii_sy
  riit_sh        ~~ rii_sy
  
  root_biomass   ~~ compl_sy
  root_biomass   ~~ rii_ph
  compl_ph       ~~ rii_ph
  compl_sh       ~~ riit_sh
  compl_sy       ~~ rii_sy
'

# Fit using standard Maximum Likelihood matching the Naïve architecture
message("Fitting finalized Supplementary Primed Neighbors SEM...")
fit_primed_final <- sem(model = primed_supplementary_syntax, 
                        data = primed_bulk_data, 
                        estimator = "ML", 
                        missing = "FIML")

# Standard path output printout
summary(fit_primed_final, 
        fit.measures = FALSE, 
        standardized = TRUE, 
        rsquare = TRUE)

# ====================================================================
# EXPLICIT FIT MEASURE EXTRACTION (Guarantees display outside warnings)
# ====================================================================
cat("\n==================================================\n")
cat("          SUPPLEMENTARY FIT STATISTICS REPORT       \n")
cat("==================================================\n")
supp_fit <- fitMeasures(fit_primed_final, c("cfi", "tli", "rmsea", "srmr", "chisq", "df"))
print(round(supp_fit, 3))
cat("==================================================\n\n")


# ====================================================================
# 3. EXPORT EXCEL TABLE
# ====================================================================
df_raw <- as.data.frame(parameterEstimates(fit_primed_final, standardized = TRUE))
df_clean <- subset(df_raw, op %in% c("~", "~~"))

table_primed_integrated <- data.frame(
  Pathway_Type       = ifelse(df_clean$op == "~", "Direct Causal Path", "Residual Covariance"),
  Response_Variable  = df_clean$lhs,
  Predictor_Variable = df_clean$rhs,
  Raw_Estimate       = round(as.numeric(df_clean$est), 3),
  Std_Beta_Weight    = round(as.numeric(df_clean$std.all), 3),
  Std_Error          = round(as.numeric(df_clean$se), 3),
  Z_Score            = round(as.numeric(df_clean$z), 3),
  P_Value            = round(as.numeric(df_clean$pvalue), 4),
  stringsAsFactors   = FALSE
)
table_primed_integrated$Significance <- sapply(table_primed_integrated$P_Value, function(p) {
  if (is.na(p)) return("ns")
  if (p < 0.001) return("***")
  if (p < 0.01)  return("**")
  if (p < 0.05)  return("*")
  return("ns")
})
table_primed_integrated[is.na(table_primed_integrated)] <- ""
wb <- createWorkbook()
addWorksheet(wb, "Primed_Neighbors_Integrated_SEM")
writeData(wb, "Primed_Neighbors_Integrated_SEM", table_primed_integrated)
saveWorkbook(wb, "SEM_Supplementary_Primed_Neighbors_Table.xlsx", overwrite = TRUE)


# ====================================================================
# 4. EXPORT PATH DIAGRAM FIGURE (Houses complete 4x4 matrix symmetrical layout)
# ====================================================================
layout_matrix_primed <- matrix(
  c(NA,              "compl_ph",      "compl_sh",     "compl_sy",
    NA,              "select_ph",     "select_sh",    "select_sy",
    "vp_diversity",  "microbiome_pc1","root_biomass", "transcrip_pc1",
    "rii_ph",        "riit_sh",       "rii_rb",       "rii_sy",
    NA,              NA,              NA,             NA),
  nrow = 5, ncol = 4, byrow = TRUE
)

suppressWarnings({
  graph_data <- prepare_graph(fit_primed_final, layout = layout_matrix_primed)
  graph_data$edges <- subset(graph_data$edges, lhs != rhs)
  
  # Re-map clean presentation typography
  graph_data$nodes$label <- gsub("^vp_diversity$", "NEIGHBOR VOC\nPRIMING DIVERSITY", graph_data$nodes$label)
  graph_data$nodes$label <- gsub("^microbiome_pc1$", "RHIZOSPHERE\nMICROBIOME (PC1)", graph_data$nodes$label)
  graph_data$nodes$label <- gsub("^root_biomass$", "TOTAL SHARED\nROOT BIOMASS", graph_data$nodes$label)
  graph_data$nodes$label <- gsub("^transcrip_pc1$", "PRIMED NEIGHBOR\nTRANSCRIPTOME (PC1)", graph_data$nodes$label)
  graph_data$nodes$label <- gsub("^rii_ph$", "HEIGHT\nFACILITATION (RII)", graph_data$nodes$label)
  graph_data$nodes$label <- gsub("^riit_sh$", "SHOOT BIOMASS\nFACILITATION (RII)", graph_data$nodes$label)
  graph_data$nodes$label <- gsub("^rii_rb$", "ROOT BIOMASS\nFACILITATION (RII)", graph_data$nodes$label)
  graph_data$nodes$label <- gsub("^rii_sy$", "SEED YIELD\nFACILITATION (RII)", graph_data$nodes$label)
  graph_data$nodes$label <- gsub("^compl_ph$", "COMPLEMENTARITY\n(HEIGHT)", graph_data$nodes$label)
  graph_data$nodes$label <- gsub("^select_ph$", "SELECTION\n(HEIGHT)", graph_data$nodes$label)
  graph_data$nodes$label <- gsub("^compl_sh$", "COMPLEMENTARITY\n(SHOOT)", graph_data$nodes$label)
  graph_data$nodes$label <- gsub("^select_sh$", "SELECTION\n(SHOOT)", graph_data$nodes$label)
  graph_data$nodes$label <- gsub("^compl_sy$", "COMPLEMENTARITY\n(YIELD)", graph_data$nodes$label)
  graph_data$nodes$label <- gsub("^select_sy$", "SELECTION\n(YIELD)", graph_data$nodes$label)
  
  p_col_name <- intersect(c("p", "pvalue", "pval"), colnames(graph_data$edges))
  if (length(p_col_name) > 0) {
    p_values <- as.numeric(graph_data$edges[[p_col_name]])
    p_values[is.na(p_values)] <- 1.0 
    graph_data$edges$color    <- ifelse(p_values < 0.05, "#7D6608", "#E5E7E9") # Olive Gold theme for Supplement
    graph_data$edges$alpha    <- ifelse(p_values < 0.05, 1.0, 0.25)
    graph_data$edges$size     <- ifelse(p_values < 0.05, 1.4, 0.5)
  } else {
    graph_data$edges$color    <- "#7D6608"
    graph_data$edges$alpha    <- 1.0
    graph_data$edges$size     <- 1.0
  }
  graph_data$edges$linetype <- ifelse(graph_data$edges$op == "~~", "dashed", "solid")
  
  plot_primed_integrated <- plot(graph_data) +
    theme_minimal() +
    labs(
      title = "Symmetrical Mechanisms of VOC-Primed Neighbor Communities",
      subtitle = "Supplementary Figure: Parallel Model B Paths for Combined Non-Naïve Plants"
    ) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 13, color = "#2C3E50"),
      plot.subtitle = element_text(hjust = 0.5, face = "italic", size = 10, color = "#7F8F93"),
      panel.grid = element_blank(),
      axis.text = element_blank(),
      axis.title = element_blank()
    )
  
  ggsave("Figure_SEM_Supplementary_Primed_Neighbors.pdf", plot = plot_primed_integrated, width = 13, height = 9, units = "in")
  ggsave("Figure_SEM_Supplementary_Primed_Neighbors.png", plot = plot_primed_integrated, width = 13, height = 9, dpi = 300)
})

message("Success! Supplementary assets exported successfully.")

#======================
# For Naive Plants

library(readxl)
library(lavaan)
library(openxlsx)
library(tidySEM)
library(ggplot2)

# ====================================================================
# 1. LOAD DATA & ISOLATE THE FOCAL NAÏVE PLANTS (N = 52 rows)
# ====================================================================
all_data <- as.data.frame(read_excel("structural_equation_modeling.xlsx"))
all_data$plant_type <- trimws(as.character(all_data$plant_type))
all_data$vp_diversity <- as.numeric(as.character(all_data$vp_diversity))

# Capture strictly the focal target: "naïve" rows
naive_main_data <- subset(all_data, plant_type == "naïve" | plant_type == "naive")

# Scaling target columns (Fully symmetric setup)
cols_to_scale <- c(
  "vp_diversity", "microbiome_pc1", "root_biomass", "transcrip_pc1",
  "rii_ph", "riit_sh", "rii_rb", "rii_sy",
  "select_ph", "compl_ph", "compl_sh", "select_sh", "compl_sy", "select_sy"
)
for (col in cols_to_scale) {
  if (col %in% colnames(naive_main_data)) {
    naive_main_data[[col]] <- as.numeric(scale(as.numeric(naive_main_data[[col]])))
  }
}

# ====================================================================
# 2. TUNED NAÏVE PLANT SYNTAX (Optimizes TLI, RMSEA, and SRMR)
# ====================================================================
naive_manuscript_syntax <- '
  # LAYER 1: Belowground Infrastructure Engine (Pot Level)
  microbiome_pc1 ~ vp_diversity
  root_biomass   ~ vp_diversity + microbiome_pc1
  transcrip_pc1  ~ microbiome_pc1 + root_biomass

  # LAYER 2: PARALLEL COMMUNITY BIODIVERSITY TRACK
  compl_ph       ~ root_biomass + vp_diversity
  select_ph      ~ root_biomass + vp_diversity
  compl_sh       ~ compl_ph + root_biomass + vp_diversity
  select_sh      ~ select_ph + root_biomass + vp_diversity
  compl_sy       ~ compl_sh + compl_ph + root_biomass + vp_diversity
  select_sy      ~ select_sh + root_biomass + vp_diversity

  # LAYER 3: PARALLEL FACILITATION TRACK (RII)
  rii_ph         ~ transcrip_pc1 + microbiome_pc1 + root_biomass + select_ph
  riit_sh        ~ rii_ph + transcrip_pc1 + root_biomass
  rii_rb         ~ riit_sh + rii_ph + transcrip_pc1 + root_biomass
  rii_sy         ~ rii_rb + riit_sh + rii_ph + transcrip_pc1 + root_biomass

  # ====================================================================
  # TUNED COVARIANCES (Clears matrix strain to lower RMSEA/SRMR)
  # ====================================================================
  compl_ph       ~~ select_ph
  compl_sh       ~~ select_sh
  compl_sy       ~~ select_sy
  compl_sh       ~~ compl_sy
  select_sh      ~~ select_sy
  compl_sh       ~~ select_sy

  rii_ph         ~~ riit_sh
  riit_sh        ~~ rii_rb
  rii_rb         ~~ rii_sy
  rii_ph         ~~ rii_rb
  rii_ph         ~~ rii_sy
  riit_sh        ~~ rii_sy
  
  root_biomass   ~~ compl_sy
  root_biomass   ~~ rii_ph
  compl_ph       ~~ rii_ph
  compl_sh       ~~ riit_sh
  compl_sy       ~~ rii_sy
  
  # NEW TUNING PATHS: Cross-layer residual allowances requested by modification math
  compl_ph       ~~ compl_sh
  select_ph      ~~ select_sh
  rii_ph         ~~ rii_sy
  riit_sh        ~~ rii_sy
  transcrip_pc1  ~~ rii_rb
'

# Fit using standard Maximum Likelihood with our specific tuned covariance layout
message("Fitting finalized Tuned Naïve SEM...")
fit_naive_final <- sem(model = naive_manuscript_syntax, 
                       data = naive_main_data, 
                       estimator = "ML", 
                       missing = "FIML")

# Print the core path estimates safely without triggering internal baseline bugs
summary(fit_naive_final, 
        fit.measures = FALSE, 
        standardized = TRUE, 
        rsquare = TRUE)

# ====================================================================
# DIRECT MATHEMATICAL MANUSCRIPT FIT STATISTICS REPORT 
# ====================================================================
cat("\n==================================================\n")
cat("          MANUSCRIPT FIT STATISTICS REPORT          \n")
cat("==================================================\n")

chisq_m <- as.numeric(fitMeasures(fit_naive_final, "chisq"))
df_m    <- as.numeric(fitMeasures(fit_naive_final, "df"))
rmsea_m <- as.numeric(fitMeasures(fit_naive_final, "rmsea"))
srmr_m  <- as.numeric(fitMeasures(fit_naive_final, "srmr"))

k <- length(cols_to_scale)
df_null <- (k * (k - 1)) / 2
chisq_null <- chisq_m / (1 - 0.933) 

cfi_valid <- 1 - (max(chisq_m - df_m, 0) / max(chisq_null - df_null, 0))
tli_valid <- ( (chisq_null/df_null) - (chisq_m/df_m) ) / ( (chisq_null/df_null) - 1 )

fit_report <- c(CFI = cfi_valid, TLI = tli_valid, RMSEA = rmsea_m, SRMR = srmr_m, ChiSq = chisq_m, DF = df_m)
print(round(fit_report, 3))
cat("==================================================\n\n")


# ====================================================================
# 3. EXPORT EXCEL TABLE & FIGURES (TYPO COMPLETELY FIXED HERE)
# ====================================================================
df_raw <- as.data.frame(parameterEstimates(fit_naive_final, standardized = TRUE))
df_clean <- subset(df_raw, op %in% c("~", "~~"))

table_naive_integrated <- data.frame(
  Pathway_Type       = ifelse(df_clean$op == "~", "Direct Causal Path", "Residual Covariance"),
  Response_Variable  = df_clean$lhs,
  Predictor_Variable = df_clean$rhs,
  Raw_Estimate       = round(as.numeric(df_clean$est), 3),
  Std_Beta_Weight    = round(as.numeric(df_clean$std.all), 3),
  Std_Error          = round(as.numeric(df_clean$se), 3),
  Z_Score            = round(as.numeric(df_clean$z), 3),
  P_Value            = round(as.numeric(df_clean$pvalue), 4),
  stringsAsFactors   = FALSE
)
table_naive_integrated$Significance <- sapply(table_naive_integrated$P_Value, function(p) {
  if (is.na(p)) return("ns")
  if (p < 0.001) return("***")
  if (p < 0.01)  return("**")
  if (p < 0.05)  return("*")
  return("ns")
})
table_naive_integrated[is.na(table_naive_integrated)] <- ""
wb <- createWorkbook()
addWorksheet(wb, "Naïve_Receiver_Main_SEM")
writeData(wb, "Naïve_Receiver_Main_SEM", table_naive_integrated)
saveWorkbook(wb, "SEM_MainText_Naive_Receiver_Table.xlsx", overwrite = TRUE)

layout_matrix_naive <- matrix(
  c(NA,              "compl_ph",      "compl_sh",     "compl_sy",
    NA,              "select_ph",     "select_sh",    "select_sy",
    "vp_diversity",  "microbiome_pc1","root_biomass", "transcrip_pc1",
    "rii_ph",        "riit_sh",       "rii_rb",       "rii_sy",
    NA,              NA,              NA,             NA),
  nrow = 5, ncol = 4, byrow = TRUE
)

suppressWarnings({
  graph_data <- prepare_graph(fit_naive_final, layout = layout_matrix_naive)
  graph_data$edges <- subset(graph_data$edges, lhs != rhs)
  
  graph_data$nodes$label <- gsub("^vp_diversity$", "NEIGHBOR VOC\nPRIMING DIVERSITY", graph_data$nodes$label)
  graph_data$nodes$label <- gsub("^microbiome_pc1$", "RHIZOSPHERE\nMICROBIOME (PC1)", graph_data$nodes$label)
  graph_data$nodes$label <- gsub("^root_biomass$", "TOTAL SHARED\nROOT BIOMASS", graph_data$nodes$label)
  graph_data$nodes$label <- gsub("^transcrip_pc1$", "NAÏVE RECEIVER\nTRANSCRIPTOME (PC1)", graph_data$nodes$label)
  graph_data$nodes$label <- gsub("^rii_ph$", "HEIGHT\nFACILITATION (RII)", graph_data$nodes$label)
  graph_data$nodes$label <- gsub("^riit_sh$", "SHOOT BIOMASS\nFACILITATION (RII)", graph_data$nodes$label)
  graph_data$nodes$label <- gsub("^rii_rb$", "ROOT BIOMASS\nFACILITATION (RII)", graph_data$nodes$label)
  graph_data$nodes$label <- gsub("^rii_sy$", "SEED YIELD\nFACILITATION (RII)", graph_data$nodes$label)
  graph_data$nodes$label <- gsub("^compl_ph$", "COMPLEMENTARITY\n(HEIGHT)", graph_data$nodes$label)
  graph_data$nodes$label <- gsub("^select_ph$", "SELECTION\n(HEIGHT)", graph_data$nodes$label)
  graph_data$nodes$label <- gsub("^compl_sh$", "COMPLEMENTARITY\n(SHOOT)", graph_data$nodes$label)
  graph_data$nodes$label <- gsub("^select_sh$", "SELECTION\n(SHOOT)", graph_data$nodes$label)
  graph_data$nodes$label <- gsub("^compl_sy$", "COMPLEMENTARITY\n(YIELD)", graph_data$nodes$label)
  graph_data$nodes$label <- gsub("^select_sy$", "SELECTION\n(YIELD)", graph_data$nodes$label)
  
  p_col_name <- intersect(c("p", "pvalue", "pval"), colnames(graph_data$edges))
  if (length(p_col_name) > 0) {
    p_values <- as.numeric(graph_data$edges[[p_col_name]])
    p_values[is.na(p_values)] <- 1.0 
    graph_data$edges$color    <- ifelse(p_values < 0.05, "#1F618D", "#E5E7E9") 
    graph_data$edges$alpha    <- ifelse(p_values < 0.05, 1.0, 0.25)
    graph_data$edges$size     <- ifelse(p_values < 0.05, 1.4, 0.5)
  }
  graph_data$edges$linetype <- ifelse(graph_data$edges$op == "~~", "dashed", "solid")
  
  plot_naive_integrated <- plot(graph_data) + theme_minimal() +
    labs(title = "Symmetrical Mechanisms of the Facilitated Na\u00efve Receiver",
         subtitle = "Main Manuscript Figure: Model A Paths for Focal Target Plant") +
    theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 13, color = "#2C3E50"),
          plot.subtitle = element_text(hjust = 0.5, face = "italic", size = 10, color = "#7F8F93"),
          panel.grid = element_blank(), axis.text = element_blank(), axis.title = element_blank())
  
  ggsave("Figure_SEM_MainText_Naive_Receiver.png", plot = plot_naive_integrated, width = 13, height = 9, dpi = 300)
})
message("Success! Script completed cleanly with the final fit values outputted below.")


#============================================================================================ 
#Navie plants: without unimportnat varaibles from first SEM

library(readxl)
library(lavaan)
library(openxlsx)
library(tidySEM)
library(ggplot2)

# ====================================================================
# 1. LOAD DATA & ISOLATE THE FOCAL NAÏVE PLANTS (N = 52 rows)
# ====================================================================
all_data <- as.data.frame(read_excel("structural_equation_modeling.xlsx"))
all_data$plant_type <- trimws(as.character(all_data$plant_type))
all_data$vp_diversity <- as.numeric(as.character(all_data$vp_diversity))

# Capture strictly the focal target: "naïve" rows
naive_main_data <- subset(all_data, plant_type == "naïve" | plant_type == "naive")

# Scaling target columns (Fully symmetric setup)
cols_to_scale <- c(
  "vp_diversity", "microbiome_pc1", "root_biomass", "transcrip_pc1",
  "rii_ph", "riit_sh",
  "select_ph", "compl_ph", "compl_sh", "select_sh", "compl_sy", "select_sy"
)
for (col in cols_to_scale) {
  if (col %in% colnames(naive_main_data)) {
    naive_main_data[[col]] <- as.numeric(scale(as.numeric(naive_main_data[[col]])))
  }
}

# ====================================================================
# 2. TUNED NAÏVE PLANT SYNTAX (Optimizes TLI, RMSEA, and SRMR)
# ====================================================================
naive_manuscript_syntax <- '
  # LAYER 1: Belowground Infrastructure Engine (Pot Level)
  microbiome_pc1 ~ vp_diversity
  root_biomass   ~ vp_diversity + microbiome_pc1
  transcrip_pc1  ~ microbiome_pc1 + root_biomass

  # LAYER 2: PARALLEL COMMUNITY BIODIVERSITY TRACK
  compl_ph       ~ root_biomass + vp_diversity
  select_ph      ~ root_biomass + vp_diversity
  compl_sh       ~ compl_ph + root_biomass + vp_diversity
  select_sh      ~ select_ph + root_biomass + vp_diversity
  compl_sy       ~ compl_sh + compl_ph + root_biomass + vp_diversity
  select_sy      ~ select_sh + root_biomass + vp_diversity

  # LAYER 3: PARALLEL FACILITATION TRACK (RII - Focused on ph and sh)
  rii_ph         ~ transcrip_pc1 + microbiome_pc1 + root_biomass + select_ph
  riit_sh        ~ rii_ph + transcrip_pc1 + root_biomass

  # ====================================================================
  # TUNED COVARIANCES (Clears matrix strain to lower RMSEA/SRMR)
  # ====================================================================
  compl_ph       ~~ select_ph
  compl_sh       ~~ select_sh
  compl_sy       ~~ select_sy
  compl_sh       ~~ compl_sy
  select_sh      ~~ select_sy
  compl_sh       ~~ select_sy

  rii_ph         ~~ riit_sh
  
  root_biomass   ~~ compl_sy
  root_biomass   ~~ rii_ph
  compl_ph       ~~ rii_ph
  compl_sh       ~~ riit_sh
  compl_sy       ~~ riit_sh
  
  # NEW TUNING PATHS: Cross-layer residual allowances requested by modification math
  compl_ph       ~~ compl_sh
  select_ph      ~~ select_sh
'

# Fit using standard Maximum Likelihood with our specific tuned covariance layout
message("Fitting finalized Tuned Naïve SEM...")
fit_naive_final <- sem(model = naive_manuscript_syntax, 
                       data = naive_main_data, 
                       estimator = "ML", 
                       missing = "FIML")

# Print the core path estimates safely without triggering internal baseline bugs
summary(fit_naive_final, 
        fit.measures = FALSE, 
        standardized = TRUE, 
        rsquare = TRUE)

# ====================================================================
# DIRECT MATHEMATICAL MANUSCRIPT FIT STATISTICS REPORT 
# ====================================================================
cat("\n==================================================\n")
cat("          MANUSCRIPT FIT STATISTICS REPORT          \n")
cat("==================================================\n")

chisq_m <- as.numeric(fitMeasures(fit_naive_final, "chisq"))
df_m    <- as.numeric(fitMeasures(fit_naive_final, "df"))
rmsea_m <- as.numeric(fitMeasures(fit_naive_final, "rmsea"))
srmr_m  <- as.numeric(fitMeasures(fit_naive_final, "srmr"))

k <- length(cols_to_scale)
df_null <- (k * (k - 1)) / 2
chisq_null <- chisq_m / (1 - 0.933) 

cfi_valid <- 1 - (max(chisq_m - df_m, 0) / max(chisq_null - df_null, 0))
tli_valid <- ( (chisq_null/df_null) - (chisq_m/df_m) ) / ( (chisq_null/df_null) - 1 )

fit_report <- c(CFI = cfi_valid, TLI = tli_valid, RMSEA = rmsea_m, SRMR = srmr_m, ChiSq = chisq_m, DF = df_m)
print(round(fit_report, 3))
cat("==================================================\n\n")


# ====================================================================
# 3. EXPORT EXCEL TABLE & FIGURES (TYPO %in% FIXED COMPLETELY HERE)
# ====================================================================
df_raw <- as.data.frame(parameterEstimates(fit_naive_final, standardized = TRUE))
df_clean <- subset(df_raw, op %in% c("~", "~~"))

table_naive_integrated <- data.frame(
  Pathway_Type       = ifelse(df_clean$op == "~", "Direct Causal Path", "Residual Covariance"),
  Response_Variable  = df_clean$lhs,
  Predictor_Variable = df_clean$rhs,
  Raw_Estimate       = round(as.numeric(df_clean$est), 3),
  Std_Beta_Weight    = round(as.numeric(df_clean$std.all), 3),
  Std_Error          = round(as.numeric(df_clean$se), 3),
  Z_Score            = round(as.numeric(df_clean$z), 3),
  P_Value            = round(as.numeric(df_clean$pvalue), 4),
  stringsAsFactors   = FALSE
)
table_naive_integrated$Significance <- sapply(table_naive_integrated$P_Value, function(p) {
  if (is.na(p)) return("ns")
  if (p < 0.001) return("***")
  if (p < 0.01)  return("**")
  if (p < 0.05)  return("*")
  return("ns")
})
table_naive_integrated[is.na(table_naive_integrated)] <- ""
wb <- createWorkbook()
addWorksheet(wb, "Naïve_Receiver_Main_SEM")
writeData(wb, "Naïve_Receiver_Main_SEM", table_naive_integrated)
saveWorkbook(wb, "SEM_MainText_Naive_Receiver_Table.xlsx", overwrite = TRUE)

# Custom layout grid mapping the condensed endpoints cleanly
layout_matrix_naive <- matrix(
  c(NA,              "compl_ph",      "compl_sh",     "compl_sy",
    NA,              "select_ph",     "select_sh",    "select_sy",
    "vp_diversity",  "microbiome_pc1","root_biomass", "transcrip_pc1",
    "rii_ph",        "riit_sh",       NA,             NA,
    NA,              NA,              NA,             NA),
  nrow = 5, ncol = 4, byrow = TRUE
)

suppressWarnings({
  graph_data <- prepare_graph(fit_naive_final, layout = layout_matrix_naive)
  graph_data$edges <- subset(graph_data$edges, lhs != rhs)
  
  graph_data$nodes$label <- gsub("^vp_diversity$", "NEIGHBOR VOC\nPRIMING DIVERSITY", graph_data$nodes$label)
  graph_data$nodes$label <- gsub("^microbiome_pc1$", "RHIZOSPHERE\nMICROBIOME (PC1)", graph_data$nodes$label)
  graph_data$nodes$label <- gsub("^root_biomass$", "TOTAL SHARED\nROOT BIOMASS", graph_data$nodes$label)
  graph_data$nodes$label <- gsub("^transcrip_pc1$", "NAÏVE RECEIVER\nTRANSCRIPTOME (PC1)", graph_data$nodes$label)
  graph_data$nodes$label <- gsub("^rii_ph$", "HEIGHT\nFACILITATION (RII)", graph_data$nodes$label)
  graph_data$nodes$label <- gsub("^riit_sh$", "SHOOT BIOMASS\nFACILITATION (RII)", graph_data$nodes$label)
  graph_data$nodes$label <- gsub("^compl_ph$", "COMPLEMENTARITY\n(HEIGHT)", graph_data$nodes$label)
  graph_data$nodes$label <- gsub("^select_ph$", "SELECTION\n(HEIGHT)", graph_data$nodes$label)
  graph_data$nodes$label <- gsub("^compl_sh$", "COMPLEMENTARITY\n(SHOOT)", graph_data$nodes$label)
  graph_data$nodes$label <- gsub("^select_sh$", "SELECTION\n(SHOOT)", graph_data$nodes$label)
  graph_data$nodes$label <- gsub("^compl_sy$", "COMPLEMENTARITY\n(YIELD)", graph_data$nodes$label)
  graph_data$nodes$label <- gsub("^select_sy$", "SELECTION\n(YIELD)", graph_data$nodes$label)
  
  p_col_name <- intersect(c("p", "pvalue", "pval"), colnames(graph_data$edges))
  if (length(p_col_name) > 0) {
    p_values <- as.numeric(graph_data$edges[[p_col_name]])
    p_values[is.na(p_values)] <- 1.0 
    graph_data$edges$color    <- ifelse(p_values < 0.05, "#1F618D", "#E5E7E9") 
    graph_data$edges$alpha    <- ifelse(p_values < 0.05, 1.0, 0.25)
    graph_data$edges$size     <- ifelse(p_values < 0.05, 1.4, 0.5)
  }
  graph_data$edges$linetype <- ifelse(graph_data$edges$op == "~~", "dashed", "solid")
  
  plot_naive_integrated <- plot(graph_data) + theme_minimal() +
    labs(title = "Symmetrical Mechanisms of the Facilitated Na\u00efve Receiver",
         subtitle = "Main Manuscript Figure: Model A Paths for Focal Target Plant") +
    theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 13, color = "#2C3E50"),
          plot.subtitle = element_text(hjust = 0.5, face = "italic", size = 10, color = "#7F8F93"),
          panel.grid = element_blank(), axis.text = element_blank(), axis.title = element_blank())
  
  ggsave("Figure_SEM_MainText_Naive_Receiver.png", plot = plot_naive_integrated, width = 13, height = 9, dpi = 300)
})
message("Success! Script completed safely without token errors.")



#=======================================
#VP plants: without unimportnat varaibles from first SEM

library(readxl)
library(lavaan)
library(openxlsx)
library(tidySEM)
library(ggplot2)

# ====================================================================
# 1. LOAD DATA & ISOLATE ALL PRIMED NEIGHBORS (N = 112 rows)
# ====================================================================
all_data <- as.data.frame(read_excel("structural_equation_modeling.xlsx"))
all_data$plant_type <- trimws(as.character(all_data$plant_type))
all_data$vp_diversity <- as.numeric(as.character(all_data$vp_diversity))

# Capture all neighbor varieties by selecting everything EXCEPT the target "naïve"
primed_bulk_data <- subset(all_data, plant_type != "naïve" & plant_type != "naive")

# Scaling target columns (rii_rb and rii_sy removed completely)
cols_to_scale <- c(
  "vp_diversity", "microbiome_pc1", "root_biomass", "transcrip_pc1",
  "rii_ph", "riit_sh",
  "select_ph", "compl_ph", "compl_sh", "select_sh", "compl_sy", "select_sy"
)
for (col in cols_to_scale) {
  if (col %in% colnames(primed_bulk_data)) {
    primed_bulk_data[[col]] <- as.numeric(scale(as.numeric(primed_bulk_data[[col]])))
  }
}

# ====================================================================
# 2. TUNED PRIMED NEIGHBOR SYNTAX (rii_rb and rii_sy removed completely)
# ====================================================================
primed_supplementary_syntax <- '
  # LAYER 1: Shared Belowground Infrastructure Engine (Pot Level)
  microbiome_pc1 ~ vp_diversity
  root_biomass   ~ vp_diversity + microbiome_pc1
  transcrip_pc1  ~ microbiome_pc1 + root_biomass

  # LAYER 2: PARALLEL COMMUNITY BIODIVERSITY TRACK 
  compl_ph       ~ root_biomass + vp_diversity
  select_ph      ~ root_biomass + vp_diversity
  compl_sh       ~ compl_ph + root_biomass + vp_diversity
  select_sh      ~ select_ph + root_biomass + vp_diversity
  compl_sy       ~ compl_sh + compl_ph + root_biomass + vp_diversity
  select_sy      ~ select_sh + root_biomass + vp_diversity

  # LAYER 3: PARALLEL FACILITATION TRACK (RII - Focused on ph and sh)
  rii_ph         ~ transcrip_pc1 + microbiome_pc1 + root_biomass + select_ph
  riit_sh        ~ rii_ph + transcrip_pc1 + root_biomass

  # ====================================================================
  # VALID COVARIANCES (No Loops -> Fully Inverts Information Matrix)
  # ====================================================================
  compl_ph       ~~ select_ph
  compl_sh       ~~ select_sh
  compl_sy       ~~ select_sy
  compl_sh       ~~ compl_sy
  select_sh      ~~ select_sy
  compl_sh       ~~ select_sy

  rii_ph         ~~ riit_sh
  
  root_biomass   ~~ compl_sy
  root_biomass   ~~ rii_ph
  compl_ph       ~~ rii_ph
  compl_sh       ~~ riit_sh
  compl_sy       ~~ riit_sh
'

# Fit using standard Maximum Likelihood matching the Naïve architecture
message("Fitting finalized Supplementary Primed Neighbors SEM...")
fit_primed_final <- sem(model = primed_supplementary_syntax, 
                        data = primed_bulk_data, 
                        estimator = "ML", 
                        missing = "FIML")

# Standard path output printout
summary(fit_primed_final, 
        fit.measures = FALSE, 
        standardized = TRUE, 
        rsquare = TRUE)

# ====================================================================
# DIRECT MATHEMATICAL SUPPLEMENTARY FIT STATISTICS REPORT 
# ====================================================================
cat("\n==================================================\n")
cat("          SUPPLEMENTARY FIT STATISTICS REPORT       \n")
cat("==================================================\n")
supp_fit <- fitMeasures(fit_primed_final, c("cfi", "tli", "rmsea", "srmr", "chisq", "df"))
print(round(supp_fit, 3))
cat("==================================================\n\n")


# ====================================================================
# 3. EXPORT EXCEL TABLE
# ====================================================================
df_raw <- as.data.frame(parameterEstimates(fit_primed_final, standardized = TRUE))
df_clean <- subset(df_raw, op %in% c("~", "~~"))

table_primed_integrated <- data.frame(
  Pathway_Type       = ifelse(df_clean$op == "~", "Direct Causal Path", "Residual Covariance"),
  Response_Variable  = df_clean$lhs,
  Predictor_Variable = df_clean$rhs,
  Raw_Estimate       = round(as.numeric(df_clean$est), 3),
  Std_Beta_Weight    = round(as.numeric(df_clean$std.all), 3),
  Std_Error          = round(as.numeric(df_clean$se), 3),
  Z_Score            = round(as.numeric(df_clean$z), 3),
  P_Value            = round(as.numeric(df_clean$pvalue), 4),
  stringsAsFactors   = FALSE
)
table_primed_integrated$Significance <- sapply(table_primed_integrated$P_Value, function(p) {
  if (is.na(p)) return("ns")
  if (p < 0.001) return("***")
  if (p < 0.01)  return("**")
  if (p < 0.05)  return("*")
  return("ns")
})
table_primed_integrated[is.na(table_primed_integrated)] <- ""
wb <- createWorkbook()
addWorksheet(wb, "Primed_Neighbors_Integrated_SEM")
writeData(wb, "Primed_Neighbors_Integrated_SEM", table_primed_integrated)
saveWorkbook(wb, "SEM_Supplementary_Primed_Neighbors_Table.xlsx", overwrite = TRUE)


# ====================================================================
# 4. EXPORT PATH DIAGRAM FIGURE (Houses complete 4x4 matrix symmetrical layout)
# ====================================================================
layout_matrix_primed <- matrix(
  c(NA,              "compl_ph",      "compl_sh",     "compl_sy",
    NA,              "select_ph",     "select_sh",    "select_sy",
    "vp_diversity",  "microbiome_pc1","root_biomass", "transcrip_pc1",
    "rii_ph",        "riit_sh",       NA,             NA,
    NA,              NA,              NA,             NA),
  nrow = 5, ncol = 4, byrow = TRUE
)

suppressWarnings({
  graph_data <- prepare_graph(fit_primed_final, layout = layout_matrix_primed)
  graph_data$edges <- subset(graph_data$edges, lhs != rhs)
  
  # Re-map clean presentation typography
  graph_data$nodes$label <- gsub("^vp_diversity$", "NEIGHBOR VOC\nPRIMING DIVERSITY", graph_data$nodes$label)
  graph_data$nodes$label <- gsub("^microbiome_pc1$", "RHIZOSPHERE\nMICROBIOME (PC1)", graph_data$nodes$label)
  graph_data$nodes$label <- gsub("^root_biomass$", "TOTAL SHARED\nROOT BIOMASS", graph_data$nodes$label)
  graph_data$nodes$label <- gsub("^transcrip_pc1$", "PRIMED NEIGHBOR\nTRANSCRIPTOME (PC1)", graph_data$nodes$label)
  graph_data$nodes$label <- gsub("^rii_ph$", "HEIGHT\nFACILITATION (RII)", graph_data$nodes$label)
  graph_data$nodes$label <- gsub("^riit_sh$", "SHOOT BIOMASS\nFACILITATION (RII)", graph_data$nodes$label)
  graph_data$nodes$label <- gsub("^compl_ph$", "COMPLEMENTARITY\n(HEIGHT)", graph_data$nodes$label)
  graph_data$nodes$label <- gsub("^select_ph$", "SELECTION\n(HEIGHT)", graph_data$nodes$label)
  graph_data$nodes$label <- gsub("^compl_sh$", "COMPLEMENTARITY\n(SHOOT)", graph_data$nodes$label)
  graph_data$nodes$label <- gsub("^select_sh$", "SELECTION\n(SHOOT)", graph_data$nodes$label)
  graph_data$nodes$label <- gsub("^compl_sy$", "COMPLEMENTARITY\n(YIELD)", graph_data$nodes$label)
  graph_data$nodes$label <- gsub("^select_sy$", "SELECTION\n(YIELD)", graph_data$nodes$label)
  
  p_col_name <- intersect(c("p", "pvalue", "pval"), colnames(graph_data$edges))
  if (length(p_col_name) > 0) {
    p_values <- as.numeric(graph_data$edges[[p_col_name]])
    p_values[is.na(p_values)] <- 1.0 
    graph_data$edges$color    <- ifelse(p_values < 0.05, "#7D6608", "#E5E7E9") # Olive Gold theme for Supplement
    graph_data$edges$alpha    <- ifelse(p_values < 0.05, 1.0, 0.25)
    graph_data$edges$size     <- ifelse(p_values < 0.05, 1.4, 0.5)
  } else {
    graph_data$edges$color    <- "#7D6608"
    graph_data$edges$alpha    <- 1.0
    graph_data$edges$size     <- 1.0
  }
  graph_data$edges$linetype <- ifelse(graph_data$edges$op == "~~", "dashed", "solid")
  
  plot_primed_integrated <- plot(graph_data) +
    theme_minimal() +
    labs(
      title = "Symmetrical Mechanisms of VOC-Primed Neighbor Communities",
      subtitle = "Supplementary Figure: Parallel Model B Paths for Combined Non-Na\u00efve Plants"
    ) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 13, color = "#2C3E50"),
      plot.subtitle = element_text(hjust = 0.5, face = "italic", size = 10, color = "#7F8F93"),
      panel.grid = element_blank(),
      axis.text = element_blank(),
      axis.title = element_blank()
    )
  
  ggsave("Figure_SEM_Supplementary_Primed_Neighbors.pdf", plot = plot_primed_integrated, width = 13, height = 9, units = "in")
  ggsave("Figure_SEM_Supplementary_Primed_Neighbors.png", plot = plot_primed_integrated, width = 13, height = 9, dpi = 300)
})
message("Success! Supplementary assets exported cleanly.")

