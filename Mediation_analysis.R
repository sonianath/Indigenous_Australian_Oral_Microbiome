############ SOCIOBIOME INFLUENCES ORAL MICROBIOME AMONG INDIGENOUS AUSTRALIANS  #######################
#title: "MEDIATION ANALYSIS ON SOCIOBIOME AND ORAL MICROIBOME"
#author: "Sonia Nath"
#date 01/03/25
setwd("~/DCP_analysis0425/R_analysis/")

#Load Hmisc library
library(Hmisc)
library(dplyr)


data <- read.delim("merged_saliva_full.tsv", header = TRUE, sep = "\t")

subset_data <- data %>%
  select(p_ID, sampleid, age, Sex, education_recode, income.factor, healthcare_card.recode,
         pay_100_recode, remoteness, smoker.factor, alcohol.factor, dentist_reason.factor,
         last_dent_visit.factor,dental_caries_severe)
head(subset_data)

subset_data <- subset_data %>%
  mutate(
    education_binary = ifelse(education_recode == "High school or less", 1, 0),
    income_binary = ifelse(income.factor == "Centrelink payment", 1, 0), 
    HCC_binary = ifelse(healthcare_card.recode == "Yes", 1, 0),
    smoking_binary = ifelse(smoker.factor == "Yes", 1, 0),
    pay100_binary = ifelse(pay_100_recode == "Yes", 1, 0),
    dental_visit_binary = ifelse(last_dent_visit.factor== "More than one year ago", 1, 0),
    dental_reason_binary = ifelse(dentist_reason.factor == "Problem", 1, 0),
    remoteness_binary = ifelse(remoteness == "Regional", 1, 0),
    alcohol_binary = ifelse(alcohol.factor == "Yes", 1, 0),
    dental_caries_binary = ifelse(dental_caries_severe == "Present", 1, 0),
    Sex_binary = ifelse(Sex== "Female", 1, 0)
    
  )
data.complete <- subset_data %>% select(sampleid, p_ID,  age, Sex, education_binary,income_binary, 
                                        HCC_binary, smoking_binary, pay100_binary, dental_visit_binary, 
                                        dental_reason_binary, remoteness_binary, alcohol_binary,
                                        dental_caries_binary)
write.table(data.complete, "data.complete.tsv", sep = "\t", row.names = FALSE, quote = FALSE)

################################################
############# PROPENSITY SCORE AND MATCHING #####
################################################
library(MatchIt)
m.out <- matchit(income_binary ~ I(age^2) + Sex+ education_binary + 
                 HCC_binary + smoking_binary + pay100_binary + dental_visit_binary+ 
                 remoteness_binary+ alcohol_binary,
                 data=data.complete, distance="logit", estimand="ATT", method='nearest', 
                 replace=TRUE, ratio=16)
summary(m.out, standardize=TRUE)
library(cobalt) 
love.plot(bal.tab(m.out, m.threshold=0.25), stat = "mean.diffs", grid=TRUE, stars="raw", abs = F)


m.out$match.matrix
bal.tab(m.out, m.threshold = 0.3, un = TRUE)
#bal.tab(m.out, v.threshold = 2)

mdata <- match.data(m.out)
head(mdata)

write.table(mdata, "mdata.tsv", sep = "\t", row.names = FALSE, quote = FALSE)
#####################################################################################
####PHYLOSEQ OBJECT######################################
#########################################################
library(phyloseq)
library(qiime2R)
physeq<-qza_to_phyloseq(
  features="table.qza",
  tree="rooted_tree.qza",
  "taxonomy.qza", 
  metadata= "mdata.tsv"
)
physeq
ps <- physeq
otu.tab <- otu_table(ps)
tax.tab <- tax_table(ps)
tree <- phy_tree(ps)
sam.dat <- sample_data(ps)

identical(rownames(otu.tab), rownames(tax.tab))
identical(rownames(otu.tab), tree$tip.label)
identical(colnames(otu.tab), rownames(sam.dat))

save(ps, file = "physeq_data.RData")
# Extract the taxonomy table as a data.frame
tax.tab <- as.data.frame( tax_table(ps) )

# Inspect it
head(tax.tab)


write.csv(otu.tab, file = "OTU_tab.csv", row.names = FALSE)
write.table(tax.tab, "taxanomy.tsv", sep = "\t", row.names = FALSE, quote = FALSE)
write.csv(sam.dat, file = "sampledata.csv", row.names = FALSE)

library(ape)
write.tree(tree, file = "physeq_tree.nwk")
ps <- physeq
################################################################################################
# Step 1: Create a relative abundance table
otu_table_rel <- transform_sample_counts(ps, function(x) x / sum(x))
# Convert to a data frame
abundance_table <- as.data.frame(t(otu_table(otu_table_rel)))

# Step 2: Ensure row names (taxa names) are column names
rownames(abundance_table) <- NULL

# Step 3: Define filtering functions
##0.001; 
abundance_filter <- function(df, min_abundance = 0.01) {
  # Ensure the data is numeric
  df <- df %>% select_if(is.numeric)
  # Retain taxa with mean relative abundance above the specified threshold
  df_filtered <- df[, colMeans(df) > min_abundance]
  return(df_filtered)
}

prevalence_filter <- function(df, min_prevalence = 0.05) {
  # Ensure the data is numeric
  df <- df %>% select_if(is.numeric)
  # Retain taxa present in at least a specified percentage of samples
  prevalence_threshold <- min_prevalence * nrow(df)
  df_filtered <- df[, colSums(df > 0) >= prevalence_threshold]
  return(df_filtered)
}

# Step 4: Apply the filters
# Adjust these thresholds as needed
min_abundance_threshold <- 0.01  # Minimum mean relative abundance
min_prevalence_threshold <- 0.05  # Minimum prevalence (50%)

# Filter by abundance
abundance_filtered_table <- abundance_filter(abundance_table, min_abundance = min_abundance_threshold)

# Filter by prevalence
final_filtered_table <- prevalence_filter(abundance_filtered_table, min_prevalence = min_prevalence_threshold)

# Step 5: Display the resulting filtered table
print(final_filtered_table)
# reorder OTU table so its rows follow the same order as mdata


#######################################################
treatment <- mdata$income_binary 
outcome <- mdata$dental_caries_binary

library(SparseMCMM)
set.seed(1234)
res=SparseMCMM(treatment, final_filtered_table, outcome, n.split=2, num.per=100)
View(res)
res

reg <- glm(outcome ~ treatment)

res_summary <- as.data.frame(res$`Esitmated Causal Effects`)
res_component_me <- as.data.frame(res$`Compontent-wise ME`)

# Save the main results to CSV files
write.csv(res_summary, "SparseMCMM_Causal_Effects.csv", row.names = FALSE)
write.csv(res_component_me, "SparseMCMM_Component_ME.csv", row.names = FALSE)

# If you need to save the entire `res` object as an R data file for later use
save(res, file = "SparseMCMM_results.RData")


# Read the CSV file
component_sp  <- read.csv("Component_ME.csv")
# Select the top 10 taxa based on the mean
top_10_taxa <- component_sp %>%
  arrange(desc(Mean)) %>%
  head(10)


library(ggplot2)

# Create the forest plot with a dark line at y = 0
Fp2 <- ggplot(top_10_taxa, aes(x = reorder(Feature, Mean), y = Mean)) +
  geom_pointrange(aes(ymin = LCI, ymax = UCI), color = "blue") +
  geom_hline(yintercept = 0, linetype = "solid", color = "black", size = 1) +  # Add a dark line at 0
  coord_flip() +  # Flip coordinates to make it a horizontal forest plot
  labs(
       x = "Taxa",
       y = "Mean (with 95% CI)- Lower education") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

print(Fp2)


library(phyloseq)
tax_tab <- tax_table(ps)
# Suppose your phyloseq object is called `ps`

# 1) Extract the tax_table as a phyloseq “tax_table” class
tax_tab <- tax_table(phyloseq())

# 2) If you want it as a plain matrix:
tax_mat <- as.matrix(tax_tab)

# 3) If you’d rather have a data.frame (with Feature IDs as rownames):
tax_df <- as.data.frame(tax_mat, stringsAsFactors = FALSE)

# 4) Inspect
head(tax_df)
write.csv(tax_df, "taxanames.csv", row.names = TRUE)


library(cowplot)

# Row 1: image1 centered, label "a" in the middle
top_row <- plot_grid(
  NULL, img_grob, NULL,
  ncol        = 3,
  rel_widths  = c(0.5, 1, 0.5),
  labels      = c("", "A", ""),
  label_size  = 16
)

# Row 2: image2 and image3 side by side, labels "b" and "c"
bottom_row <- plot_grid(
  Fp1, Fp2,
  ncol        = 2,
  rel_widths  = c(1, 1),
  labels      = c("B", "C"),
  label_size  = 16
)

# Combine into final 2‑row layout
Figure_4<- plot_grid(
  top_row,
  bottom_row,
  ncol        = 1,
  rel_heights = c(1, 1)
)

print(Figure_4)
Figure_4 <- ggdraw() + draw_plot(Figure_4) + 
  theme(plot.background = element_rect(fill = "white", color = "white"))
ggsave("Figure_4.svg", plot = Figure_4, device = "svg", width = 12, height = 10, units = "in")
ggsave("Figure_4.png", plot = Figure_4, width = 12, height = 10, dpi = 600)
