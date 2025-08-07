############ SOCIOBIOME INFLUENCES ORAL MICROBIOME AMONG INDIGENOUS AUSTRALIANS  #######################
#title: "R ANALYSIS ON ASSOCIATION OF SOCIOBIOME AND ORAL MICROBIOME"
#author: "Sonia Nath"
#date 01/03/25

#Clear existing data and graphics
rm(list=ls())
graphics.off()

setwd("~/DCP_analysis0425//R_analysis")

#Library the packages
library(Biostrings)
library(qiime2R)
library(ggpubr)
library(rstatix)
library(ggplot2)
library(phyloseq)
library(ggplot2)
library(dplyr)
library(tidyr)
####################################
####Creating a phyloseq object#####
###################################


physeq <- qza_to_phyloseq(
  features = "table.qza",
  tree = "rooted_tree.qza",
  taxonomy = "taxonomy.qza",
  metadata = "merged_saliva_full.tsv" 
)


ps<- physeq ## creating a copy for rarefaction 
ps1<- physeq    #creating a copy of the original phyloseq object for filtering
ps2 <- physeq #another copy for safekeeping. 

#############################
#######################################################################################
##############  Summarising the  raw phyloseq object #############################
#######################################################################################
summarize_phyloseq(physeq) #gives the brief summary of the samples and the data

summary(sample_sums(physeq)) #fives the min, max, median, mean for the reads

#Assessing the phyloseq object
ntaxa(physeq) # gives the number of ASVs #1927
nsamples(physeq) #number of samples
sample_names(physeq)[1:5] #overview of sample names 
rank_names(physeq)  #Rank names
sample_variables(physeq)  # the variables in the metadata

otu_table(physeq)[1:5, 1:5] ## the feature table 

#######################################################################################
##############  Creating a alpha rarefaction plot #############################
#######################################################################################
# Choose appropriate rarefaction depths (e.g., from 1000 to max read depth)
depths <- c(100, 500, 1000, 2000)  # Example values

compute_rarefaction_data <- function(physeq, depths, measure = "Shannon") {
  rarefaction_list <- lapply(depths, function(d) {
    rarefied <- rarefy_even_depth(physeq, sample.size = d, rngseed = 123, verbose = FALSE, replace = FALSE)
    div <- estimate_richness(rarefied, measures = measure)
    div$SampleID <- rownames(div)
    div$Depth <- d
    div
  })
  
  all_div <- bind_rows(rarefaction_list)
  
  # Merge in Sample_Type metadata
  meta <- data.frame(sample_data(physeq)) %>%
    tibble::rownames_to_column("SampleID") %>%
    select(SampleID, Sample_Type)  # change to match your metadata variable name
  
  left_join(all_div, meta, by = "SampleID")
}

# Your phyloseq object is assumed to be called physeq
rarefaction_df <- compute_rarefaction_data(physeq, depths, measure = "Shannon")

rarefaction_plot <- ggplot(rarefaction_df, aes(x = Depth, y = Shannon, group = SampleID, color = Sample_Type)) +
  geom_line(alpha = 0.7) +
  labs(x = "Sequencing Depth",
       y = "Shannon Diversity",
       title = "Alpha Rarefaction Curves by Sample Type") +
  theme_minimal()
#Supplementary Figure

################################################################
##### RAREFACTON PLOT FOR SALIVA AND PLAQUE ######
##############################################################
library(MicrobiotaProcess)
set.seed(1024)
rareres <- get_rarecurve(obj=physeq, chunks=400)

p_rare <- ggrarecurve(obj=rareres,
                      indexNames=c("Observe","Shannon"),
) +
  theme(legend.spacing.y=unit(0.01,"cm"),
        legend.text=element_text(size=4))
print(p_rare)
# Save the plot as SVG
ggsave(filename = "rarefaction_plaque.svg", plot = p_rare, device = "svg", width = 10, height = 8)
ggsave(filename = "rarefaction_saliva.svg", plot = p_rare, device = "svg", width = 10, height = 8)


############## ############## ############## ############## 
############## FILTERING STEPS ############### 
##########STEP 1 ############## ############## 
##Removing ASVs with zero count
any(taxa_sums(ps1) == 0) # check if any ASVs are not present in any samples
#TRUE
ps1a <- prune_taxa(taxa_sums(ps1) > 0, ps1)
# check again if any OTUs are not present in any samples
any(taxa_sums(ps1a) == 0) ### Should be false this time
ntaxa(ps1a) #1426. ##1547
##########

taxa_abundance <- data.frame(Abundance = taxa_sums(ps1a))

ggplot(taxa_abundance, aes(x = Abundance)) +
  geom_histogram(bins = 50, fill = "steelblue", alpha = 0.7) +
  theme_minimal() +
  labs(title = "Distribution of OTU Abundance", x = "Abundance (Read Counts)", y = "Number of OTUs") +
  scale_x_log10()  # Log scale for better visibility
############## ############## 
#########     STEP 2     ############## ############## 
############## ############## ############## 
#######Prevalence Filtering to 5%  ##############
prevalence <- apply(otu_table(ps1a), 1, function(x) sum(x > 0)) / nsamples(ps1a)
ps1a <- prune_taxa(prevalence > 0.05, ps1a)  # Keeping ASVs found in >5% of samples,removes taxa present in fewer than 5 samples
ntaxa(ps1a) #549. #686
ntaxa(ps1) - ntaxa(ps1a) #1378 removed. #1241
############## ############## 
##############      Step 3.   #################### ############## 
############## ############## ############## 
######. Abundance Threshold Filtering #########
ps1a <- prune_taxa(taxa_sums(ps1a) > 10, ps1a) 
ntaxa(ps1a) #549  #685 Removes ASV with a total abundance below 10 reads( all samples sum should be 10)

############## ############## 
######Step 4     #########
############## ############## 
### Removing contaminants-- Choloroplast and Mitochrondria #######
ps1a <- subset_taxa(ps1a,Class!="c__Chloroplast")
ps1a <- subset_taxa(ps1a,Order!="o__Mitochondria")
ntaxa(ps1a) ##544 #678

############## ############## ############## ############## 
###In the next step we are sorting the samples
sort(sample_sums(ps1a)) ##showing high read depth close 12k
summary(sample_sums(ps1a)) #fives the min, max, median, mean for the reads
############## ############## ############## ############## 

############## ############## ############## ############## ############## 
############## ############## RAREFYING THE SAMPLES FOR ALPHA DIVERSITY ############## 
############## ############## ############## ############## ############## 
#Checked the unfiltered data for the lowest sequencing depth

summary(sample_sums(ps1)) #min depth was 12506, using 12000
ps <- rarefy_even_depth(ps, rngseed=123, sample.size=12000, replace=FALSE)
summary(sample_sums(ps1)) #min depth was 12506, using 17729
ps <- rarefy_even_depth(ps, rngseed=123, sample.size=17729, replace=FALSE)

######################################################################
############## ALPHA DIVERSITY ############################
##########################################
richness <- estimate_richness(ps)
head(richness)

alpha_diversity <- data.frame(sample_data(ps), richness)
write.table(alpha_diversity,
        file = "alpha_diversity.tsv", 
        sep = "\t", col.names = TRUE, row.names = FALSE, quote = FALSE)

symnum.args <- list(
  cutpoints = c(0, 0.0001, 0.001, 0.01, 0.05, 1),
  symbols = c("****", "***", "**", "*", "ns")
)

####################################################################################
######################### CALCULATING ALPHA DIVERSITY FOR ALL VARIABLES ######
####################################################################################
#1."age", age_category
#2."Sex", 
#3. "education_recode",
#4. income.source
#5. "people_stayed_category",
#6. "pay_100_recode",
#7. "healthcare_card.recode",
#8, "remoteness", 
#9. "Decile" (cat), Decline.1 (cont), DQuartile, RQuartile
#10."last_dent_visit.factor",
#11. "dentist_reason.factor",
#12."dentist_cost.factor",
#13."smoking_history",
#14."alcohol.factor","drink_alcohol.factor",
#15.  "gen_health_rating.factor_srcombined",
#16. "diab_total"
#17. "oral_health_rating.factor_srcombined",
#18. "OHRQoL",
#19. "dental_caries_severe"
#20. Periodontitis 

###########################################################################
######################### 1.  AGE CATEGORY ##################################################
###########################################################################
sample_data(ps)$age_category <- factor(sample_data(ps)$age_category, 
                                       levels = c("18-34 years", "35-54 years", "> 55 years"))


group_levels <- levels(sample_data(ps)$age_category)
comps <- combn(group_levels, 2, simplify = FALSE)  # Pairwise comparisons
print(comps)
#STATS
kruskal.test(richness$Observed ~ sample_data(ps)$age_category)
kruskal.test(richness$Shannon ~ sample_data(ps)$age_category)
library(dunn.test)

# Perform Dunn's test for pairwise comparisons
dunn_pa_o <- dunn.test(alpha_diversity$Observed, alpha_diversity$age_category, 
                       method="bonferroni")
print(dunn_pa_o)
dunn_pa_s <- dunn.test(alpha_diversity$Shannon, alpha_diversity$age_category, 
                       method="bonferroni")
print(dunn_pa_s)
#PLOT
p1 <- plot_richness(ps, x = "age_category", measures = c("Observed", "Shannon"), 
                    color = "age_category") +
  geom_violin(aes(fill = age_category), 
              color = "black", alpha = 0.6, width = 0.7, 
              draw_quantiles = c(0.25, 0.5, 0.75)) +  # Violin plot with enhanced visibility
  geom_jitter(aes(color = age_category), 
              position = position_jitter(width = 0.15, height = 0), 
              size = 2, alpha = 0.7) +  # Improved jitter with reduced overlap
  scale_fill_manual(values = c("18-34 years" = "#D55E00", "35-54 years" = "#0072B2", "> 55 years" = "#7570b3")) +  # Custom fill colors
  scale_color_manual(values = c("18-34 years" = "#D55E00", "35-54 years" = "#0072B2", "> 55 years" = "#7570b3")) +  # Custom jitter colors
  labs(x = "Age category", y = "Alpha Diversity Measures") +
  theme_minimal(base_size = 14) +  # Larger base font size for clarity
  theme(
    strip.background = element_blank(), 
    legend.position = "none",
    axis.text = element_text(size = 14, face = "bold"),
    axis.title = element_text(size = 16, face = "bold"),
    plot.title = element_text(size = 18, face = "bold", hjust = 0.5)
  ) +
  stat_compare_means(comparisons = comps, label.y = c(5, 7, 6), method = "wilcox.test",  
                     label = "p.signif", symnum.args = symnum.args, size = 5) +  # Larger significance labels
  stat_compare_means(label.y = 7, size = 5)  # Overall p-value, larger text

print(p1)
####################################################################################################
######################### 2. SEX ###################################################################
###########################################################################
sample_data(ps)$Sex<- factor(sample_data(ps)$Sex)
group_levels <- levels(sample_data(ps)$Sex)
comps <- combn(group_levels, 2, simplify = FALSE)
print(comps)
#STAT
wilcox.test(Observed ~ Sex, data = alpha_diversity)
wilcox.test(Shannon ~ Sex, data = alpha_diversity)
#PLOT
p2 <- plot_richness(ps, x = "Sex", measures = c("Observed", "Shannon"), 
                    color = "Sex") +
  geom_violin(aes(fill = Sex), 
              color = "black", alpha = 0.6, width = 0.7, 
              draw_quantiles = c(0.25, 0.5, 0.75)) +  # Violin plot with enhanced visibility
  geom_jitter(aes(color = Sex), 
              position = position_jitter(width = 0.15, height = 0), 
              size = 2, alpha = 0.7) +  # Improved jitter with reduced overlap
  scale_fill_manual(values = c("Female" = "#D55E00", "Male" = "#0072B2")) +  # Custom fill colors
  scale_color_manual(values = c("Female" = "#D55E00", "Male" = "#0072B2")) +  # Custom jitter colors
  labs(x = "Gender", y = "Alpha Diversity Measures") +
  theme_minimal(base_size = 14) +  # Larger base font size for clarity
  theme(
    strip.background = element_blank(), 
    legend.position = "none",
    axis.text = element_text(size = 14, face = "bold"),
    axis.title = element_text(size = 16, face = "bold"),
    plot.title = element_text(size = 18, face = "bold", hjust = 0.5)
  ) +
  stat_compare_means(comparisons = comps, label.y = c(5, 7, 6), method = "wilcox.test",  
                     label = "p.signif", symnum.args = symnum.args, size = 5) +  # Larger significance labels
  stat_compare_means(label.y = 7, size = 5)  # Overall p-value, larger text

print(p2)
###########################################################################
######################### 3.EDUACATION #########################
###########################################################################
sample_data(ps)$education_recode<- factor(sample_data(ps)$education_recode)
group_levels <- levels(sample_data(ps)$education_recode)
comps <- combn(group_levels, 2, simplify = FALSE)
print(comps)
#STATS
wilcox.test(Observed ~ education_recode, data = alpha_diversity)
wilcox.test(Shannon ~ education_recode, data = alpha_diversity)

#PLOT
p3 <- plot_richness(ps, x = "education_recode", measures = c("Observed", "Shannon"), 
                    color = "education_recode") +
  geom_violin(aes(fill = education_recode), 
              color = "black", alpha = 0.6, width = 0.7, 
              draw_quantiles = c(0.25, 0.5, 0.75)) +  # Violin plot with enhanced visibility
  geom_jitter(aes(color = education_recode), 
              position = position_jitter(width = 0.15, height = 0), 
              size = 2, alpha = 0.7) +  # Improved jitter with reduced overlap
  scale_fill_manual(values = c("High school or less" = "#D55E00", "Tertiary education" = "#0072B2")) +  # Custom fill colors
  scale_color_manual(values = c("High school or less" = "#D55E00", "Tertiary education" = "#0072B2")) +  # Custom jitter colors
  labs(x = "Education", y = "Alpha Diversity Measures") +
  theme_minimal(base_size = 14) +  # Larger base font size for clarity
  theme(
    strip.background = element_blank(), 
    legend.position = "none",
    axis.text = element_text(size = 14, face = "bold"),
    axis.title = element_text(size = 16, face = "bold"),
    plot.title = element_text(size = 18, face = "bold", hjust = 0.5)
  ) +
  stat_compare_means(comparisons = comps, label.y = c(5, 7, 6), method = "wilcox.test",  
                     label = "p.signif", symnum.args = symnum.args, size = 5) +  # Larger significance labels
  stat_compare_means(label.y = 7, size = 5)  # Overall p-value, larger text

print(p3)
p_education<-p3


###########################################################################
######################### 4.  INCOME SOURCE ##################################################
###########################################################################
sample_data(ps)$income.factor <- factor(sample_data(ps)$income.factor)
group_levels <- levels(sample_data(ps)$income.factor)
comps <- combn(group_levels, 2, simplify = FALSE)
print(comps)
# STAT
wilcox.test(Observed ~ income.factor, data = alpha_diversity)
wilcox.test(Shannon ~ income.factor, data = alpha_diversity)



#PLOT
p4 <- plot_richness(ps, x = "income.factor", measures = c("Observed", "Shannon"), 
                     color = "income.factor") +
  geom_violin(aes(fill = income.factor), 
              color = "black", alpha = 0.6, width = 0.7, 
              draw_quantiles = c(0.25, 0.5, 0.75)) +  # Violin plot with enhanced visibility
  geom_jitter(aes(color = income.factor), 
              position = position_jitter(width = 0.15, height = 0), 
              size = 2, alpha = 0.7) +  # Improved jitter with reduced overlap
  scale_fill_manual(values = c("Centrelink payment" = "#D55E00", "Job" = "#0072B2")) +  # Custom fill colors
  scale_color_manual(values = c("Centrelink payment" = "#D55E00", "Job" = "#0072B2")) +  # Custom jitter colors
  labs(x = "Income source", y = "Alpha Diversity Measures") +
  theme_minimal(base_size = 14) +  # Larger base font size for clarity
  theme(
    strip.background = element_blank(), 
    legend.position = "none",
    axis.text = element_text(size = 14, face = "bold"),
    axis.title = element_text(size = 16, face = "bold"),
    plot.title = element_text(size = 18, face = "bold", hjust = 0.5)
  ) +
  stat_compare_means(comparisons = comps, label.y = c(5, 7, 6), method = "wilcox.test",  
                     label = "p.signif", symnum.args = symnum.args, size = 5) +  # Larger significance labels
  stat_compare_means(label.y = 7, size = 5)  # Overall p-value, larger text

print(p4)
###########################################################################
######################### 5.  HOUSEHOLD CROWDING #########################
###########################################################################
sample_data(ps)$people_stayed_category <- factor(sample_data(ps)$people_stayed_category, 
                                                 levels = c("0-4", ">4") )
group_levels <- levels(sample_data(ps)$people_stayed_category)
comps <- combn(group_levels, 2, simplify = FALSE)
wilcox.test(Observed ~ people_stayed_category, data = alpha_diversity)
wilcox.test(Shannon ~ people_stayed_category, data = alpha_diversity)
p5 <- plot_richness(ps, x = "people_stayed_category", measures = c("Observed", "Shannon"), 
                     color = "people_stayed_category") +
  geom_violin(aes(fill = people_stayed_category), 
              color = "black", alpha = 0.6, width = 0.7, 
              draw_quantiles = c(0.25, 0.5, 0.75)) +  # Violin plot with enhanced visibility
  geom_jitter(aes(color = people_stayed_category), 
              position = position_jitter(width = 0.15, height = 0), 
              size = 2, alpha = 0.7) +  # Improved jitter with reduced overlap
  scale_fill_manual(values = c("0-4" = "#D55E00", ">4" = "#0072B2")) +  # Custom fill colors
  scale_color_manual(values = c("0-4" = "#D55E00", ">4" = "#0072B2")) +  # Custom jitter colors
  labs(x = "People staying in household", y = "Alpha Diversity Measures") +
  theme_minimal(base_size = 14) +  # Larger base font size for clarity
  theme(
    strip.background = element_blank(), 
    legend.position = "none",
    axis.text = element_text(size = 14, face = "bold"),
    axis.title = element_text(size = 16, face = "bold"),
    plot.title = element_text(size = 18, face = "bold", hjust = 0.5)
  ) +
  stat_compare_means(comparisons = comps, label.y = c(5, 7, 6), method = "wilcox.test",  
                     label = "p.signif", symnum.args = symnum.args, size = 5) +  # Larger significance labels
  stat_compare_means(label.y = 7, size = 5)  # Overall p-value, larger text

print(p5)
###########################################################################
######################### 6.  DIFFICULTY IN PAYING $100 FOR DENTAL TREATMENT #########################
###########################################################################
sample_data(ps)$pay_100_recode <- factor(sample_data(ps)$pay_100_recode)
group_levels <- levels(sample_data(ps)$pay_100_recode)
comps <- combn(group_levels, 2, simplify = FALSE)
#STAT
wilcox.test(Observed ~ pay_100_recode, data = alpha_diversity)
wilcox.test(Shannon ~ pay_100_recode, data = alpha_diversity)
#PLOT
p6 <- plot_richness(ps, x = "pay_100_recode", measures = c("Observed", "Shannon"), 
                     color = "pay_100_recode") +
  geom_violin(aes(fill = pay_100_recode), 
              color = "black", alpha = 0.6, width = 0.7, 
              draw_quantiles = c(0.25, 0.5, 0.75)) +  # Violin plot with enhanced visibility
  geom_jitter(aes(color = pay_100_recode), 
              position = position_jitter(width = 0.15, height = 0), 
              size = 2, alpha = 0.7) +  # Improved jitter with reduced overlap
  scale_fill_manual(values = c("Hard" = "#D55E00", "Not hard" = "#0072B2")) +  # Custom fill colors
  scale_color_manual(values = c("Hard" = "#D55E00", "Not hard" = "#0072B2")) +  # Custom jitter colors
  labs(x = "Paying $100 for dental", y = "Alpha Diversity Measures") +
  theme_minimal(base_size = 14) +  # Larger base font size for clarity
  theme(
    strip.background = element_blank(), 
    legend.position = "none",
    axis.text = element_text(size = 14, face = "bold"),
    axis.title = element_text(size = 16, face = "bold"),
    plot.title = element_text(size = 18, face = "bold", hjust = 0.5)
  ) +
  stat_compare_means(comparisons = comps, label.y = c(5, 7, 6), method = "wilcox.test",  
                     label = "p.signif", symnum.args = symnum.args, size = 5) +  # Larger significance labels
  stat_compare_means(label.y = 7, size = 5)  # Overall p-value, larger text

print(p6)
###########################################################################
######################### 7. OWNERSHIP OF HEALTHCARE CARD #########################
###########################################################################
sample_data(ps)$healthcare_card.recode <- factor(sample_data(ps)$healthcare_card.recode, 
                                                 levels = c("Yes", "No"))
group_levels <- levels(sample_data(ps)$healthcare_card.recode)
comps <- combn(group_levels, 2, simplify = FALSE)
print(comps)
#STATS
wilcox.test(Observed ~ healthcare_card.recode, data = alpha_diversity)
wilcox.test(Shannon ~ healthcare_card.recode, data = alpha_diversity)
#PLOT
p7 <- plot_richness(ps, x = "healthcare_card.recode", measures = c("Observed", "Shannon"), 
                     color = "healthcare_card.recode") +
  geom_violin(aes(fill = healthcare_card.recode), 
              color = "black", alpha = 0.6, width = 0.7, 
              draw_quantiles = c(0.25, 0.5, 0.75)) +  # Violin plot with enhanced visibility
  geom_jitter(aes(color = healthcare_card.recode), 
              position = position_jitter(width = 0.15, height = 0), 
              size = 2, alpha = 0.7) +  # Improved jitter with reduced overlap
  scale_fill_manual(values = c("Yes" = "#D55E00", "No" = "#0072B2")) +  # Custom fill colors
  scale_color_manual(values = c("Yes" = "#D55E00", "No" = "#0072B2")) +  # Custom jitter colors
  labs(x = "Healthcare card ownership", y = "Alpha Diversity Measures") +
  theme_minimal(base_size = 14) +  # Larger base font size for clarity
  theme(
    strip.background = element_blank(), 
    legend.position = "none",
    axis.text = element_text(size = 14, face = "bold"),
    axis.title = element_text(size = 16, face = "bold"),
    plot.title = element_text(size = 18, face = "bold", hjust = 0.5)
  ) +
  stat_compare_means(comparisons = comps, label.y = c(5, 7, 6), method = "wilcox.test",  
                     label = "p.signif", symnum.args = symnum.args, size = 5) +  # Larger significance labels
  stat_compare_means(label.y = 7, size = 5)  # Overall p-value, larger text

print(p7)
################################## ######################### ######################### 
######################### 8. SEIFA INDEX ######################### ######################### 
######################### ######################### ######################### 
sample_data(ps)$DQuartile<- factor(sample_data(ps)$DQuartile)
group_levels <- levels(sample_data(ps)$DQuartile)
comps <- combn(group_levels, 2, simplify = FALSE)
print(comps)
#STATS
kruskal.test(Observed ~ Drank, data = alpha_diversity)
kruskal.test(Shannon ~ Drank, data = alpha_diversity)
library(dunn.test)
# Perform Dunn's test for pairwise comparisons
dunn_pa_o <- dunn.test(alpha_diversity$Observed, alpha_diversity$DRank, 
                       method="bonferroni")
print(dunn_pa_o)
dunn_pa_s <- dunn.test(alpha_diversity$Shannon, alpha_diversity$DRank, 
                       method="bonferroni")
print(dunn_pa_s)
#PLOT
p8 <- plot_richness(ps, x = "DQuartile", measures = c("Observed", "Shannon"), 
                    color = "DQuartile") +
  geom_violin(aes(fill = DQuartile), 
              color = "black", alpha = 0.6, width = 0.7, 
              draw_quantiles = c(0.25, 0.5, 0.75)) +  # Violin plot with enhanced visibility
  geom_jitter(aes(color = DQuartile), 
              position = position_jitter(width = 0.15, height = 0), 
              size = 2, alpha = 0.7) +  # Improved jitter with reduced overlap
  scale_fill_manual(values = c("Q1" = "#D55E00", "Q2" = "#0072B2","Q3"= "#7570b3", "Q4" = "#006400" )) +  
  scale_color_manual(values = c("Q1" = "#D55E00", "Q2" = "#0072B2", "Q3"= "#7570b3", "Q4" = "#006400" )) +  # Custom jitter colors
  labs(x = "SEIFA Index", y = "Alpha Diversity Measures") +
  theme_minimal(base_size = 14) +  # Larger base font size for clarity
  theme(
    strip.background = element_blank(), 
    legend.position = "none",
    axis.text = element_text(size = 14, face = "bold"),
    axis.title = element_text(size = 16, face = "bold"),
    plot.title = element_text(size = 18, face = "bold", hjust = 0.5)
  ) +
  stat_compare_means(comparisons = comps, label.y = c(5, 7, 6), method = "wilcox.test",  
                     label = "p.signif", symnum.args = symnum.args, size = 5) +  # Larger significance labels
  stat_compare_means(label.y = 7, size = 5)  # Overall p-value, larger text

print(p8)
###########################################################################
######################### 9. REMOTENESS INDEX #########################
###########################################################################
sample_data(ps)$remoteness<- factor(sample_data(ps)$remoteness)
group_levels <- levels(sample_data(ps)$remoteness)
comps <- combn(group_levels, 2, simplify = FALSE)
print(comps)
#STATS
wilcox.test(Observed ~ remoteness, data = alpha_diversity)
wilcox.test(Shannon ~ remoteness, data = alpha_diversity)
#PLOT
p9 <- plot_richness(ps, x = "remoteness", measures = c("Observed", "Shannon"), 
                    color = "remoteness") +
  geom_violin(aes(fill = remoteness), 
              color = "black", alpha = 0.6, width = 0.7, 
              draw_quantiles = c(0.25, 0.5, 0.75)) +  # Violin plot with enhanced visibility
  geom_jitter(aes(color = remoteness), 
              position = position_jitter(width = 0.15, height = 0), 
              size = 2, alpha = 0.7) +  # Improved jitter with reduced overlap
  scale_fill_manual(values = c("Metropolitan" = "#D55E00", "Regional" = "#0072B2")) +  # Custom fill colors
  scale_color_manual(values = c("Metropolitan" = "#D55E00", "Regional" = "#0072B2")) +  # Custom jitter colors
  labs(x = "Location", y = "Alpha Diversity Measures") +
  theme_minimal(base_size = 14) +  # Larger base font size for clarity
  theme(
    strip.background = element_blank(), 
    legend.position = "none",
    axis.text = element_text(size = 14, face = "bold"),
    axis.title = element_text(size = 16, face = "bold"),
    plot.title = element_text(size = 18, face = "bold", hjust = 0.5)
  ) +
  stat_compare_means(comparisons = comps, label.y = c(5, 7, 6), method = "wilcox.test",  
                     label = "p.signif", symnum.args = symnum.args, size = 5) +  # Larger significance labels
  stat_compare_means(label.y = 7, size = 5)  # Overall p-value, larger text

print(p9)
######################### ######################### ######################### 
######################### 10.  LAST DENTAL VISIT ######################### 
######################### ######################### ######################### 
sample_data(ps)$last_dent_visit.factor <- factor(sample_data(ps)$last_dent_visit.factor)
group_levels <- levels(sample_data(ps)$last_dent_visit.factor)
comps <- combn(group_levels, 2, simplify = FALSE)
#STATS
wilcox.test(Observed ~ last_dent_visit.factor, data = alpha_diversity)
wilcox.test(Shannon ~ last_dent_visit.factor, data = alpha_diversity)
#PLOT
p10 <- plot_richness(ps, x = "last_dent_visit.factor", measures = c("Observed", "Shannon"), 
                     color = "last_dent_visit.factor") +
  geom_violin(aes(fill = last_dent_visit.factor), 
              color = "black", alpha = 0.6, width = 0.7, 
              draw_quantiles = c(0.25, 0.5, 0.75)) +  # Violin plot with enhanced visibility
  geom_jitter(aes(color = last_dent_visit.factor), 
              position = position_jitter(width = 0.15, height = 0), 
              size = 2, alpha = 0.7) +  # Improved jitter with reduced overlap
  scale_fill_manual(values = c("Less than one year ago" = "#D55E00", "More than one year ago" = "#0072B2")) +  # Custom fill colors
  scale_color_manual(values = c("Less than one year ago" = "#D55E00", "More than one year ago" = "#0072B2")) +  # Custom jitter colors
  labs(x = "Last dental visit", y = "Alpha Diversity Measures") +
  theme_minimal(base_size = 14) +  # Larger base font size for clarity
  theme(
    strip.background = element_blank(), 
    legend.position = "none",
    axis.text = element_text(size = 14, face = "bold"),
    axis.title = element_text(size = 16, face = "bold"),
    plot.title = element_text(size = 18, face = "bold", hjust = 0.5)
  ) +
  stat_compare_means(comparisons = comps, label.y = c(5, 7, 6), method = "wilcox.test",  
                     label = "p.signif", symnum.args = symnum.args, size = 5) +  # Larger significance labels
  stat_compare_means(label.y = 7, size = 5)  # Overall p-value, larger text

print(p10)
######################### ######################### ######################### 
######################### 11. REASON FOR DENTAL VISIT ######################### 
######################### ######################### ######################### 
sample_data(ps)$dentist_reason.factor <- factor(sample_data(ps)$ohip_dentist_reason.factor)
group_levels <- levels(sample_data(ps)$dentist_reason.factor)
comps <- combn(group_levels, 2, simplify = FALSE)
#STAT
wilcox.test(Observed ~ dentist_reason.factor, data = alpha_diversity)
wilcox.test(Shannon ~ dentist_reason.factor, data = alpha_diversity)
#PLOT
p11 <- plot_richness(ps, x = "dentist_reason.factor", measures = c("Observed", "Shannon"), 
                     color = "dentist_reason.factor") +
  geom_violin(aes(fill = dentist_reason.factor), 
              color = "black", alpha = 0.6, width = 0.7, 
              draw_quantiles = c(0.25, 0.5, 0.75)) +  # Violin plot with enhanced visibility
  geom_jitter(aes(color = dentist_reason.factor), 
              position = position_jitter(width = 0.15, height = 0), 
              size = 2, alpha = 0.7) +  # Improved jitter with reduced overlap
  scale_fill_manual(values = c("Check-up" = "#D55E00", "Problem" = "#0072B2")) +  # Custom fill colors
  scale_color_manual(values = c("Check-up" = "#D55E00", "Problem" = "#0072B2")) +  # Custom jitter colors
  labs(x = "Reason for dental visit", y = "Alpha Diversity Measures") +
  theme_minimal(base_size = 14) +  # Larger base font size for clarity
  theme(
    strip.background = element_blank(), 
    legend.position = "none",
    axis.text = element_text(size = 14, face = "bold"),
    axis.title = element_text(size = 16, face = "bold"),
    plot.title = element_text(size = 18, face = "bold", hjust = 0.5)
  ) +
  stat_compare_means(comparisons = comps, label.y = c(5, 7, 6), method = "wilcox.test",  
                     label = "p.signif", symnum.args = symnum.args, size = 5) +  # Larger significance labels
  stat_compare_means(label.y = 7, size = 5)  # Overall p-value, larger text

print(p11)
######################### ######################### ######################### ######################### 
######################### 12. NOT VISITING THE DENTIST DUE TO COST######################### 
######################### ######################### ######################### 
sample_data(ps)$dentist_cost.factor <- factor(sample_data(ps)$dentist_cost.factor, 
                                              levels = c("Yes", "No"))
group_levels <- levels(sample_data(ps)$dentist_cost.factor)
comps <- combn(group_levels, 2, simplify = FALSE)
#STATS
wilcox.test(Observed ~ dentist_cost.factor, data = alpha_diversity)
wilcox.test(Shannon ~ dentist_cost.factor, data = alpha_diversity)
#PLOT
p12 <- plot_richness(ps, x = "dentist_cost.factor", measures = c("Observed", "Shannon"), 
                     color = "dentist_cost.factor") +
  geom_violin(aes(fill = dentist_cost.factor), 
              color = "black", alpha = 0.6, width = 0.7, 
              draw_quantiles = c(0.25, 0.5, 0.75)) +  # Violin plot with enhanced visibility
  geom_jitter(aes(color = dentist_cost.factor), 
              position = position_jitter(width = 0.15, height = 0), 
              size = 2, alpha = 0.7) +  # Improved jitter with reduced overlap
  scale_fill_manual(values = c("Yes" = "#D55E00", "No" = "#0072B2")) +  # Custom fill colors
  scale_color_manual(values = c("Yes" = "#D55E00", "No" = "#0072B2")) +  # Custom jitter colors
  labs(x = "Not visiting dentist due to cost", y = "Alpha Diversity Measures") +
  theme_minimal(base_size = 14) +  # Larger base font size for clarity
  theme(
    strip.background = element_blank(), 
    legend.position = "none",
    axis.text = element_text(size = 14, face = "bold"),
    axis.title = element_text(size = 16, face = "bold"),
    plot.title = element_text(size = 18, face = "bold", hjust = 0.5)
  ) +
  stat_compare_means(comparisons = comps, label.y = c(5, 7, 6), method = "wilcox.test",  
                     label = "p.signif", symnum.args = symnum.args, size = 5) +  # Larger significance labels
  stat_compare_means(label.y = 7, size = 5)  # Overall p-value, larger text

print(p12)
###########################################################################
######################### 13. SMOKING ##################################################
###########################################################################
sample_data(ps)$smoking_history <- factor(sample_data(ps)$smoking_history,
                                          levels = c("Current Smoker", "Past Smoker",
                                                    "Non-Smoker"))
group_levels <- levels(sample_data(ps)$smoking_history)
comps <- combn(group_levels, 2, simplify = FALSE)
print(comps)
#STAT
kruskal.test(richness$Observed ~ sample_data(ps)$smoking_history)
kruskal.test(richness$Shannon ~ sample_data(ps1)$smoking_history)
library(dunn.test)
# Perform Dunn's test for pairwise comparisons
dunn_pa_o <- dunn.test(alpha_diversity$Observed, alpha_diversity$smoking_history, 
                       method="bonferroni")
print(dunn_pa_o)
dunn_pa_s <- dunn.test(alpha_diversity$Shannon, alpha_diversity$smoking_history, 
                       method="bonferroni")
print(dunn_pa_s)
#PLOT
p13 <- plot_richness(ps, x = "smoking_history", measures = c("Observed", "Shannon"), 
                     color = "smoking_history") +
  geom_violin(aes(fill = smoking_history), 
              color = "black", alpha = 0.6, width = 0.7, 
              draw_quantiles = c(0.25, 0.5, 0.75)) +  # Violin plot with quartiles
  geom_jitter(aes(color = smoking_history), 
              position = position_jitter(width = 0.15, height = 0), 
              size = 2, alpha = 0.7) +  # Improved jitter with reduced overlap
  scale_fill_manual(values = c("Current Smoker" = "#D55E00", 
                               "Past Smoker" = "#0072B2", 
                               "Non-Smoker" = "#7570b3")) +  # Fixed color definitions
  scale_color_manual(values = c("Current Smoker" = "#D55E00", 
                                "Past Smoker" = "#0072B2", 
                                "Non-Smoker" = "#7570b3")) +  # Fixed color definitions
  labs(x = "Smoking History", y = "Alpha Diversity Measures") +  # Corrected axis label
  theme_minimal(base_size = 14) +  # Larger base font size for clarity
  theme(
    strip.background = element_blank(), 
    legend.position = "right",
    axis.text = element_text(size = 14, face = "bold"),
    axis.title = element_text(size = 16, face = "bold"),
    plot.title = element_text(size = 18, face = "bold", hjust = 0.5)
  ) +
  stat_compare_means(comparisons = comps, label.y = c(5, 7, 6), method = "wilcox.test",  
                     label = "p.signif", symnum.args = symnum.args, size = 5) +  # Larger significance labels
  stat_compare_means(label.y = 7, size = 5)  # Overall p-value, larger text

print(p13)
###########################################################################
######################### 14. ALCOHOL CONSUMPTION ##################################################
###########################################################################
sample_data(ps)$alcohol.factor<- factor(sample_data(ps)$alcohol.factor, levels = c("Yes", "No"))
group_levels <- levels(sample_data(ps)$alcohol.factor)
comps <- combn(group_levels, 2, simplify = FALSE)
print(comps)
#STAT
wilcox.test(Observed ~ alcohol.factor, data = alpha_diversity)
wilcox.test(Shannon ~ alcohol.factor, data = alpha_diversity)
#PLOT
p14 <- plot_richness(ps, x = "alcohol.factor", measures = c("Observed", "Shannon"), 
                    color = "alcohol.factor") +
  geom_violin(aes(fill = alcohol.factor), 
              color = "black", alpha = 0.6, width = 0.7, 
              draw_quantiles = c(0.25, 0.5, 0.75)) +  # Violin plot with enhanced visibility
  geom_jitter(aes(color = alcohol.factor), 
              position = position_jitter(width = 0.15, height = 0), 
              size = 2, alpha = 0.7) +  # Improved jitter with reduced overlap
  scale_fill_manual(values = c("Yes" = "#D55E00", "No" = "#0072B2")) +  # Custom fill colors
  scale_color_manual(values = c("Yes" = "#D55E00", "No" = "#0072B2")) +  # Custom jitter colors
  labs(x = "Alcohol consumption", y = "Alpha Diversity Measures") +
  theme_minimal(base_size = 14) +  # Larger base font size for clarity
  theme(
    strip.background = element_blank(), 
    legend.position = "none",
    axis.text = element_text(size = 14, face = "bold"),
    axis.title = element_text(size = 16, face = "bold"),
    plot.title = element_text(size = 18, face = "bold", hjust = 0.5)
  ) +
  stat_compare_means(comparisons = comps, label.y = c(5, 7, 6), method = "wilcox.test",  
                     label = "p.signif", symnum.args = symnum.args, size = 5) +  # Larger significance labels
  stat_compare_means(label.y = 7, size = 5)  # Overall p-value, larger text

print(p14)
####################################################################################################
######################### 15.  SELF RATED GENERAL HEALTH RATING #########################
###########################################################################
sample_data(ps)$gen_health_rating.factor_srcombined <- factor(sample_data(ps)$gen_health_rating.factor_srcombined)
group_levels <- levels(sample_data(ps)$gen_health_rating.factor_srcombined)
comps <- combn(group_levels, 2, simplify = FALSE)
print(comps)
#STATS
wilcox.test(Observed ~ gen_health_rating.factor_srcombined, data = alpha_diversity)
wilcox.test(Shannon ~ gen_health_rating.factor_srcombined, data = alpha_diversity)
#PLOT
p15 <- plot_richness(ps, x = "gen_health_rating.factor_srcombined", measures = c("Observed", "Shannon"), 
                    color = "gen_health_rating.factor_srcombined") +
  geom_violin(aes(fill = gen_health_rating.factor_srcombined), 
              color = "black", alpha = 0.6, width = 0.7, 
              draw_quantiles = c(0.25, 0.5, 0.75)) +  # Violin plot with enhanced visibility
  geom_jitter(aes(color = gen_health_rating.factor_srcombined), 
              position = position_jitter(width = 0.15, height = 0), 
              size = 2, alpha = 0.7) +  # Improved jitter with reduced overlap
  scale_fill_manual(values = c("Good" = "#D55E00", "Poor" = "#0072B2")) +  # Custom fill colors
  scale_color_manual(values = c("Good" = "#D55E00", "Poor" = "#0072B2")) +  # Custom jitter colors
  labs(x = "Self-rated general health", y = "Alpha Diversity Measures") +
  theme_minimal(base_size = 14) +  # Larger base font size for clarity
  theme(
    strip.background = element_blank(), 
    legend.position = "none",
    axis.text = element_text(size = 14, face = "bold"),
    axis.title = element_text(size = 16, face = "bold"),
    plot.title = element_text(size = 18, face = "bold", hjust = 0.5)
  ) +
  stat_compare_means(comparisons = comps, label.y = c(5, 7, 6), method = "wilcox.test",  
                     label = "p.signif", symnum.args = symnum.args, size = 5) +  # Larger significance labels
  stat_compare_means(label.y = 7, size = 5)  # Overall p-value, larger text

print(p15)

###########################################################################
######################### 16. DIABETES #########################
###########################################################################
sample_data(ps)$diab_total<- factor(sample_data(ps)$diab_total)
group_levels <- levels(sample_data(ps)$diab_total)
comps <- combn(group_levels, 2, simplify = FALSE)
print(comps)
wilcox.test(Observed ~ diab_total, data = alpha_diversity)
wilcox.test(Shannon ~ diab_total, data = alpha_diversity)
p16 <- plot_richness(ps, x = "diab_total", measures = c("Observed", "Shannon"), 
                    color = "diab_total") +
  geom_violin(aes(fill = diab_total), 
              color = "black", alpha = 0.6, width = 0.7, 
              draw_quantiles = c(0.25, 0.5, 0.75)) +  # Violin plot with enhanced visibility
  geom_jitter(aes(color = diab_total), 
              position = position_jitter(width = 0.15, height = 0), 
              size = 2, alpha = 0.7) +  # Improved jitter with reduced overlap
  scale_fill_manual(values = c("Diabetes" = "#D55E00", "No diabetes" = "#0072B2")) +  # Custom fill colors
  scale_color_manual(values = c("Diabetes" = "#D55E00", "No diabetes" = "#0072B2")) +  # Custom jitter colors
  labs(x = "Diabetes", y = "Alpha Diversity Measures") +
  theme_minimal(base_size = 14) +  # Larger base font size for clarity
  theme(
    strip.background = element_blank(), 
    legend.position = "none",
    axis.text = element_text(size = 14, face = "bold"),
    axis.title = element_text(size = 16, face = "bold"),
    plot.title = element_text(size = 18, face = "bold", hjust = 0.5)
  ) +
  stat_compare_means(comparisons = comps, label.y = c(5, 7, 6), method = "wilcox.test",  
                     label = "p.signif", symnum.args = symnum.args, size = 5) +  # Larger significance labels
  stat_compare_means(label.y = 7, size = 5)  # Overall p-value, larger text

print(p16)
################################################################################################
################ 17. Self rated oral healtH ################################################
########################################################################
sample_data(ps)$oral_health_rating.factor_srcombined <- 
  factor(sample_data(ps)$oral_health_rating.factor_srcombined
  )
group_levels <- levels(sample_data(ps)$oral_health_rating.factor_srcombined)
comps <- combn(group_levels, 2, simplify = FALSE)
print(comps)
#STAT
wilcox.test(Observed ~ oral_health_rating.factor_srcombined, data = alpha_diversity)
wilcox.test(Shannon ~ oral_health_rating.factor_srcombined, data = alpha_diversity)
#PLOT
p17 <- plot_richness(ps, x = "oral_health_rating.factor_srcombined", measures = c("Observed", "Shannon"), 
                     color = "oral_health_rating.factor_srcombined") +
  geom_violin(aes(fill = oral_health_rating.factor_srcombined), 
              color = "black", alpha = 0.6, width = 0.7, 
              draw_quantiles = c(0.25, 0.5, 0.75)) +  # Violin plot with enhanced visibility
  geom_jitter(aes(color = oral_health_rating.factor_srcombined), 
              position = position_jitter(width = 0.15, height = 0), 
              size = 2, alpha = 0.7) +  # Improved jitter with reduced overlap
  scale_fill_manual(values = c("Good" = "#D55E00", "Poor" = "#0072B2")) +  # Custom fill colors
  scale_color_manual(values = c("Good" = "#D55E00", "Poor" = "#0072B2")) +  # Custom jitter colors
  labs(x = "Self rated oral health", y = "Alpha Diversity Measures") +
  theme_minimal(base_size = 14) +  # Larger base font size for clarity
  theme(
    strip.background = element_blank(), 
    legend.position = "none",
    axis.text = element_text(size = 14, face = "bold"),
    axis.title = element_text(size = 16, face = "bold"),
    plot.title = element_text(size = 18, face = "bold", hjust = 0.5)
  ) +
  stat_compare_means(comparisons = comps, label.y = c(5, 7, 6), method = "wilcox.test",  
                     label = "p.signif", symnum.args = symnum.args, size = 5) +  # Larger significance labels
  stat_compare_means(label.y = 7, size = 5)  # Overall p-value, larger text
print(p17)
########################################################################
######################## 18. ORAL HEALTH RELATED QUALITY OF LIFE ########################
########################################################################
sample_data(ps)$OHRQoL <- factor(sample_data(ps)$OHRQoL)
group_levels <- levels(sample_data(ps)$OHRQoL)
comps <- combn(group_levels, 2, simplify = FALSE)
print(comps)
#STATS
wilcox.test(Observed ~ OHRQoL, data = alpha_diversity)
wilcox.test(Shannon ~ OHRQoL, data = alpha_diversity)
#PLOT
p18 <- plot_richness(ps, x = "OHRQoL", measures = c("Observed", "Shannon"), 
                     color = "OHRQoL") +
  geom_violin(aes(fill = OHRQoL), 
              color = "black", alpha = 0.6, width = 0.7, 
              draw_quantiles = c(0.25, 0.5, 0.75)) +  # Violin plot with enhanced visibility
  geom_jitter(aes(color = OHRQoL), 
              position = position_jitter(width = 0.15, height = 0), 
              size = 2, alpha = 0.7) +  # Improved jitter with reduced overlap
  scale_fill_manual(values = c("Good OHRQoL" = "#D55E00", "Poor OHRQoL" = "#0072B2")) +  # Custom fill colors
  scale_color_manual(values = c("Good OHRQoL" = "#D55E00", "Poor OHRQoL" = "#0072B2")) +  # Custom jitter colors
  labs(x = "Oral Health Related Quality of Life", y = "Alpha Diversity Measures") +
  theme_minimal(base_size = 14) +  # Larger base font size for clarity
  theme(
    strip.background = element_blank(), 
    legend.position = "none",
    axis.text = element_text(size = 14, face = "bold"),
    axis.title = element_text(size = 16, face = "bold"),
    plot.title = element_text(size = 18, face = "bold", hjust = 0.5)
  ) +
  stat_compare_means(comparisons = comps, label.y = c(5, 7, 6), method = "wilcox.test",  
                     label = "p.signif", symnum.args = symnum.args, size = 5) +  # Larger significance labels
  stat_compare_means(label.y = 7, size = 5)  # Overall p-value, larger text

print(p18)

##################################################
######################### 19.  DENTAL CARIES #########################
##################################################
# Convert dental_caries to a factor
sample_data(ps)$dental_caries_severe <- as.factor(sample_data(ps)$dental_caries_severe)

# Get the levels of the dental_caries factor
group_levels <- levels(sample_data(ps)$dental_caries_severe)
comps <- combn(group_levels, 2, simplify = FALSE)
print(comps)
#STATS
wilcox.test(Observed ~ dental_caries_severe, data = alpha_diversity)
wilcox.test(Shannon ~ dental_caries_severe, data = alpha_diversity)
#PLOT
p19 <- plot_richness(ps, x = "dental_caries_severe", measures = c("Observed", "Shannon"), 
                    color = "dental_caries_severe") +
  geom_violin(aes(fill = dental_caries_severe), 
              color = "black", alpha = 0.6, width = 0.7, 
              draw_quantiles = c(0.25, 0.5, 0.75)) +  # Violin plot with enhanced visibility
  geom_jitter(aes(color = dental_caries_severe), 
              position = position_jitter(width = 0.15, height = 0), 
              size = 2, alpha = 0.7) +  # Improved jitter with reduced overlap
  scale_fill_manual(values = c("Present" = "#D55E00", "Absent" = "#0072B2")) +  # Custom fill colors
  scale_color_manual(values = c("Present" = "#D55E00", "Absent" = "#0072B2")) +  # Custom jitter colors
  labs(x = "Dental Caries", y = "Alpha Diversity Measures") +
  theme_minimal(base_size = 14) +  # Larger base font size for clarity
  theme(
    strip.background = element_blank(), 
    legend.position = "none",
    axis.text = element_text(size = 14, face = "bold"),
    axis.title = element_text(size = 16, face = "bold"),
    plot.title = element_text(size = 18, face = "bold", hjust = 0.5)
  ) +
  stat_compare_means(comparisons = comps, label.y = c(5, 7, 6), method = "wilcox.test",  
                     label = "p.signif", symnum.args = symnum.args, size = 5) +  # Larger significance labels
  stat_compare_means(label.y = 7, size = 5)  # Overall p-value, larger text

print(p19)
##################################################
######################### 20.  PERIODONTITIS #########################
##################################################
sample_data(ps)$Periodontitis <- 
  factor(sample_data(ps)$Periodontitis
  )
group_levels <- levels(sample_data(ps)$Periodontitis)
comps <- combn(group_levels, 2, simplify = FALSE)
print(comps)
#STAT
wilcox.test(Observed ~ Periodontitis, data = alpha_diversity)
wilcox.test(Shannon ~ Periodontitis, data = alpha_diversity)
#PLOT
p20- <- plot_richness(ps, x = "Periodontitis", measures = c("Observed", "Shannon"), 
                     color = "Periodontitis") +
  geom_violin(aes(fill = Periodontitis), 
              color = "black", alpha = 0.6, width = 0.7, 
              draw_quantiles = c(0.25, 0.5, 0.75)) +  # Violin plot with enhanced visibility
  geom_jitter(aes(color = oral_health_rating.factor_srcombined), 
              position = position_jitter(width = 0.15, height = 0), 
              size = 2, alpha = 0.7) +  # Improved jitter with reduced overlap
  scale_fill_manual(values = c("Good" = "#D55E00", "Poor" = "#0072B2")) +  # Custom fill colors
  scale_color_manual(values = c("Good" = "#D55E00", "Poor" = "#0072B2")) +  # Custom jitter colors
  labs(x = "Self rated oral health", y = "Alpha Diversity Measures") +
  theme_minimal(base_size = 14) +  # Larger base font size for clarity
  theme(
    strip.background = element_blank(), 
    legend.position = "none",
    axis.text = element_text(size = 14, face = "bold"),
    axis.title = element_text(size = 16, face = "bold"),
    plot.title = element_text(size = 18, face = "bold", hjust = 0.5)
  ) +
  stat_compare_means(comparisons = comps, label.y = c(5, 7, 6), method = "wilcox.test",  
                     label = "p.signif", symnum.args = symnum.args, size = 5) +  # Larger significance labels
  stat_compare_means(label.y = 7, size = 5)  # Overall p-value, larger text

print(p20)
#######################
model_vars <- c("age",
  "Sex",   "education_recode", "income.factor","healthcare_card.recode", 
  "pay_100_recode",  "remoteness",
  "Drank",  "smoking_history", "alcohol.factor", 
  "oral_health_rating.factor_srcombined", "dental_caries_severe"

)

# Create formulas for Observed and Shannon
formula_obs <- as.formula(
  paste("Observed ~", paste(model_vars, collapse = " + "))
)
formula_shannon <- as.formula(
  paste("Shannon ~", paste(model_vars, collapse = " + "))
)

# Fit linear models
glm_obs <- glm.nb(formula_obs, data = alpha_diversity)
summary(glm_obs)
full_model_obs <- tbl_regression(glm_obs,
                                   exponentiate = T,
                                   pvalue_fun = ~style_pvalue(.x, digits = 2))
full_model_obs
gtsave(as_gt(full_model_obs), here('full_model_obs.docx'))

glm_shannon <- glm.nb(formula_shannon, data = alpha_diversity)
summary(glm_shannon)
full_model_shannon <- tbl_regression(glm_shannon,
                                 exponentiate = T,
                                 pvalue_fun = ~style_pvalue(.x, digits = 2))
full_model_shannon
gtsave(as_gt(full_model_shannon), here('full_model_shannon.docx'))



BIC(glm_obs)
vif(glm_obs)
exp(coef(glm_obs))

drop1(glm_obs)

anova_obs <- aov(formula_obs, data = alpha_diversity)
anova(lm_obs)
summary(anova_obs)

lm_shannon <- lm(formula_shannon, data = alpha_diversity)
anova(lm_shannon)

############################################################
##################### BETA DIVERSITY ##############
######################################################################
library(microViz)
##Fixing the tables
phyloseq_validate(ps1a)
#tax_fix_interactips1#tax_fix_interactive(ps1)

ps1a %>%
  tax_fix(
    min_length = 4,
    unknowns = c(""),
    sep = " ", anon_unique = TRUE,
    suffix_rank = "classified"
  )

ps3 <- tax_fix(ps1a)  
phyloseq_validate(ps3)
ps3 %>% tax_fix(unknowns = c("uncultured"))
ps3 <- ps3 %>% tax_fix(unknowns = c("uncultured"))
#####################################################################################
##################### AITCHISONS FOR CALCULATING DISTANCE FOR BETA DIVERSITY ######################
#####################################################################################
aitchison_dists <- ps3 %>%
  tax_transform("identity", rank = "Genus") %>%
  dist_calc("aitchison")
###############################################################
aitchison_dists %>%
  dist_permanova(
    seed = 1234, 
    n_processes = 2, n_perms = 999, 
    variables = "age_category")

aitchison_dists %>%
  dist_permanova(
    seed = 1234, 
    n_processes = 1, n_perms = 999, 
    variables = "Sex")

aitchison_dists %>%
  dist_permanova(
    seed = 1234, 
    n_processes = 1, n_perms = 999, 
    variables = "education_recode")

aitchison_dists %>%
  dist_permanova(
    seed = 1234, 
    n_processes = 1, n_perms = 999, 
    variables = "income.factor")

aitchison_dists %>%
  dist_permanova(
    seed = 1234,
    n_processes = 1, n_perms = 999, 
    variables = "people_stayed_category")

aitchison_dists %>%
  dist_permanova(
    seed = 1234,  
    n_processes = 1, n_perms = 999, 
    variables = "pay_100_recode")

aitchison_dists %>%
  dist_permanova(
    seed = 1234,
    n_processes = 1, n_perms = 999, 
    variables = "healthcare_card.factor")

aitchison_dists %>%
  dist_permanova(
    seed = 1234,
    n_processes = 1, n_perms = 999,
    variables = "DRank")

aitchison_dists %>%
  dist_permanova(
    seed = 1234, 
    n_processes = 1, n_perms = 999,
    variables = "remoteness")

aitchison_dists %>%
  dist_permanova(
    seed = 1234, 
    n_processes = 1, n_perms = 999,
    variables = "last_dent_visit.factor")

aitchison_dists %>%
  dist_permanova(
    seed = 1234,
    n_processes = 1, n_perms = 999, 
    variables = "dentist_reason.factor")

aitchison_dists %>%
  dist_permanova(
    seed = 1234,
    n_processes = 1, n_perms = 999,
    variables = "dentist_cost.factor")

aitchison_dists %>%
  dist_permanova(
    seed = 1234,
    n_processes = 1, n_perms = 999,
    variables = "smoking_history")

aitchison_dists %>%
  dist_permanova(
    seed = 1234,
    n_processes = 1, n_perms = 999,
    variables = "alcohol.factor")

aitchison_dists %>%
  dist_permanova(
    seed = 1234,
    n_processes = 1, n_perms = 999,
    variables = "gen_health_rating.factor_srcombined")

aitchison_dists %>%
  dist_permanova(
    seed = 1234,
    n_processes = 1, n_perms = 999, # you should use at least 999!
    variables = "diab_total")

aitchison_dists %>%
  dist_permanova(
    seed = 1234,
    n_processes = 1, n_perms = 999,
    variables = "oral_health_rating.factor_srcombined")

aitchison_dists %>%
  dist_permanova(
    seed = 1234, 
    n_processes = 1, n_perms = 99,
    variables = "OHRQoL")

aitchison_dists %>%
  dist_permanova(
    seed = 1234,
    n_processes = 1, n_perms = 999,
    variables = "dental_caries_severe")
################################################################
######## RUNNING THE BETA DIVERSITY MODELDS ######################
##################################################################
aitchison_dists %>%
  dist_permanova(
    seed = 1234,
    n_processes = 1, n_perms = 999,
    variables = c("Sex",  "age",  "education_recode", "income.factor",
                   "healthcare_card.recode", "pay_100_recode", "remoteness", "DRank", 
                  "last_dent_visit.factor", "dentist_reason.factor","dentist_cost.factor",
                  "smoking_history", "alcohol.factor", "oral_health_rating.factor_srcombined",
                  "dental_caries_severe"))
################################################################
############## BETA DIVERSITY PLOTS ###########################
################################################################
a_education <- ps3%>%
  tax_filter(min_prevalence = 2.5 / 100, verbose = FALSE) %>%
  tax_agg(rank = "Genus") %>%
  dist_calc(dist = "aitchison") %>%
  ord_calc(method = "NMDS") %>%
  ord_plot(alpha = 0.4, size = 2, color = "education_recode") +
  theme_classic(10) +
  coord_fixed(0.7) +
  stat_ellipse(aes(color = education_recode)) +
  scale_color_brewer(palette = "Set1")


a_income <- ps3%>%
  tax_filter(min_prevalence = 2.5 / 100, verbose = FALSE) %>%
  tax_agg(rank = "Genus") %>%
  dist_calc(dist = "aitchison") %>%
  ord_calc(method = "NMDS") %>%
  ord_plot(alpha = 0.4, size = 2, color = "income.factor") +
  theme_classic(12) +
  coord_fixed(0.7) +
  stat_ellipse(aes(color = income.factor)) +
  scale_color_brewer(palette = "Set1")

a_hcc <- ps3%>%
  tax_filter(min_prevalence = 2.5 / 100, verbose = FALSE) %>%
  tax_agg(rank = "Genus") %>%
  dist_calc(dist = "aitchison") %>%
  ord_calc(method = "NMDS") %>%
  ord_plot(alpha = 0.4, size = 2, color = "healthcare_card.recode") +
  theme_classic(12) +
  coord_fixed(0.7) +
  stat_ellipse(aes(color = healthcare_card.recode)) +
  scale_color_brewer(palette = "Set1")


a_dv<- ps3%>%
  tax_filter(min_prevalence = 2.5 / 100, verbose = FALSE) %>%
  tax_agg(rank = "Genus") %>%
  dist_calc(dist = "aitchison") %>%
  ord_calc(method = "NMDS") %>%
  ord_plot(alpha = 0.4, size = 2, color = "last_dent_visit.factor") +
  theme_classic(12) +
  coord_fixed(0.7) +
  stat_ellipse(aes(color = last_dent_visit.factor)) +
  scale_color_brewer(palette = "Set1")

a_smoking<- ps3%>%
  tax_filter(min_prevalence = 2.5 / 100, verbose = FALSE) %>%
  tax_agg(rank = "Genus") %>%
  dist_calc(dist = "aitchison") %>%
  ord_calc(method = "NMDS") %>%
  ord_plot(alpha = 0.4, size = 2, color = "smoking_history") +
  theme_classic(12) +
  coord_fixed(0.7) +
  stat_ellipse(aes(color = smoking_history)) +
  scale_color_brewer(palette = "Set1")

a_sroh<- ps3%>%
  tax_filter(min_prevalence = 2.5 / 100, verbose = FALSE) %>%
  tax_agg(rank = "Genus") %>%
  dist_calc(dist = "aitchison") %>%
  ord_calc(method = "NMDS") %>%
  ord_plot(alpha = 0.4, size = 2, color = "oral_health_rating.factor_srcombined") +
  theme_classic(12) +
  coord_fixed(0.7) +
  stat_ellipse(aes(color = oral_health_rating.factor_srcombined)) +
  scale_color_brewer(palette = "Set1")

a_caries<- ps3%>%
  tax_filter(min_prevalence = 2.5 / 100, verbose = FALSE) %>%
  tax_agg(rank = "Genus") %>%
  dist_calc(dist = "aitchison") %>%
  ord_calc(method = "NMDS") %>%
  ord_plot(alpha = 0.4, size = 2, color = "dental_caries_severe") +
  theme_classic(12) +
  coord_fixed(0.7) +
  stat_ellipse(aes(color = dental_caries_severe)) +
  scale_color_brewer(palette = "Set1")




################################################################
#################### CREATING A BAR PLOT WITH  R2 PERMANOVA VALUES ######
####################################################################
data <- read.csv("aitchisonmodel_plaque.csv")  
data <- read.csv("aitchisonmodel_saliva.csv")
# Ensure your CSV contains the following columns:
# Variable: Names of covariates
# R2: PERMANOVA R-squared values
# p_value: P-value

# Category is a factor
data$Category <- factor(data$Category, levels = unique(data$Category))

# within each Category, reordering Variable by R2
data <- data %>%
  group_by(Category) %>%
  arrange(R2) %>%
  mutate(Var_f = factor(Variable, levels = unique(Variable))) %>%
  ungroup()

perm_saliva_facet <- ggplot(data, aes(x = R2, y = Var_f, fill = R2)) +
  geom_col(color = "black", width = 0.7) +
  geom_text(aes(label = Significant), 
            hjust = -0.1, 
            size = 4, 
            color = "black") +
  scale_fill_gradient(low = "lightpink", high = "lightblue") +
  facet_wrap(~ Category, scales = "free_y", ncol = 1) +
  labs(
    x = "R² (Aitchison distance-Saliva)",
    y = NULL
  ) +
  coord_cartesian(xlim = c(0, max(data$R2) * 1.1)) +
  theme_minimal(base_size = 12) +
  theme(
    strip.text = element_text(size = 13, face = "bold"),
    axis.text.y = element_text(size = 11),
    axis.text.x = element_text(size = 11),
    axis.title.x = element_text(size = 13, face = "bold"),
    panel.spacing = unit(1, "lines")
  )

print(perm_saliva_facet)


perm_plaque_facet <- ggplot(data, aes(x = R2, y = Var_f, fill = R2)) +
  geom_col(color = "black", width = 0.7) +
  geom_text(aes(label = Significant), 
            hjust = -0.1, 
            size = 4, 
            color = "black") +
  scale_fill_gradient(low = "lightpink", high = "lightblue") +
  facet_wrap(~ Category, scales = "free_y", ncol = 1) +
  labs(
    x = "R² (Aitchison distance-Plaque)",
    y = NULL
  ) +
  coord_cartesian(xlim = c(0, max(data$R2) * 1.1)) +
  theme_minimal(base_size = 12) +
  theme(
    strip.text = element_text(size = 13, face = "bold"),
    axis.text.y = element_text(size = 11),
    axis.text.x = element_text(size = 11),
    axis.title.x = element_text(size = 13, face = "bold"),
    panel.spacing = unit(1, "lines")
  )

print(perm_plaque_facet)

########################################################
################## FIGURE 2 ###########################
######################################################
#includes alpha and beta diversity in panel 2a on education, income source, healthcare card ownership, dental caries. 
library(cowplot)

Figure_2a <- plot_grid(
  p3,            a_education,   p4,         a_income,
  p7,            a_hcc,         p19,        a_caries,
  ncol        = 4,
  labels      = LETTERS[1:8],
  label_size  = 14,
  rel_widths  = c(1.5, 2.5, 1.5, 2.5),  # col1/3 smaller, col2/4 larger
  rel_heights = c(1, 1)                 # two rows of equal height
)

print(Figure_2a)

Figure_2b <- plot_grid(
  perm_saliva_facet,  # panel G
  perm_plaque_facet,  # panel H
  ncol        = 2,
  labels      = c("G", "H"),
  label_size  = 16,
  rel_widths  = c(1, 1)   # make the saliva panel slightly wider if you like
)
Figure_2b

Figure_2 <- plot_grid(
  Figure_2a,    # left: panels A–H
  Figure_2b,    # right: panels G & H (permanova)
  ncol        = 2,
  rel_widths  = c(2, 1),   # giving Figure_2a twice the width of Figure_2b
  align       = "h"        # aligning horizontally
)

Figure_2 <- ggdraw(Figure_2) +
  theme(
    plot.background = element_rect(fill = "white", color = NA)
  )

print(Figure_2)


ggsave("Figure_2.svg",
       plot   = Figure_2,
       device = "svg",
       width  = 46,   # e.g. 16 inches wide
       height = 15,   # e.g. 10 inches tall
       dpi    = 300)



######################################################################
############################ RDA ANALYSIS ############################
###########################################################################
library(stringr)
library(phyloseq)
library(ggplot2)
library(microViz)
renamer <- function(x) str_replace(x, pattern = "_", replacement = " ")# first we make a function that replaces any unwanted "_" in our taxa labels with spaces

ps_transformed <- ps3 %>%
  ps_mutate(
    Older_adults = ifelse(age_category == "> 55 years", yes = 1, no = 0),
    Secondary_education_or_less = ifelse(education_recode == "High school or less", yes = 1, no = 0),
    Regional = ifelse(remoteness == "Regional", yes = 1, no = 0),
    Low_SES = ifelse(Drank == "Q1", yes = 1, no = 0),
    Healthcare_card = ifelse(healthcare_card.recode == "Yes", yes = 1, no = 0),
    Alcohol_consumer = ifelse(alcohol.factor == "Yes", yes = 1, no = 0),                        
    Paying_100_hard_dental = ifelse(pay_100_recode == "Hard", yes = 1, no = 0),
    Poor_self_rated_oral_health = ifelse(oral_health_rating.factor_srcombined == "Poor", yes = 1, no = 0),
    Dental_caries = ifelse(dental_caries_severe== "Present", yes =1, no= 0), 
    Centrelink_income = ifelse(income.factor == "Centrelink payment", yes=1, no=0),
    Smoker= ifelse(smoking_history == "Current Smoker", yes=1, no=0), 
    Problem_dental_check =ifelse(dentist_reason.factor == "Problem", yes=1, no=0),
    Last_dent_visit_1_yr_less= ifelse(last_dent_visit.factor == "Less than one year ago", yes=1, no=0)
  ) %>%
  tax_transform("clr", rank = "Genus") 


rda_result_s <- ps_transformed %>%
  ord_calc(
    constraints = c("Older_adults","Secondary_education_or_less", "Regional", "Low_SES",
                     "Healthcare_card", "Alcohol_consumer", 
                    "Paying_100_hard_dental",  "Poor_self_rated_oral_health", 
                    "Dental_caries", "Centrelink_income", "Smoker", 
                    "Problem_dental_check","Last_dent_visit_1_yr_less" ),
    method = "RDA",
    scale_cc = FALSE
  ) %>%
  ord_plot(
    colour = "age_category", size = 4, alpha = 0.5, shape = "age_category",
    auto_caption = NA, 
    plot_taxa = 1:20, taxon_renamer = renamer, 
    tax_vec_length = 6, 
    tax_lab_length = 8, 
    tax_lab_style = tax_lab_style(size = 1.8, alpha = 0.5),
    constraint_vec_length = 12, 
    constraint_vec_style = vec_constraint(2, alpha = 0.5),
    constraint_lab_style = constraint_lab_style(size = 4)
  ) +
  scale_colour_brewer(palette = "Set1")
print(rda_result_s)
# Save the plot as SVG
ggsave(filename = "rda_plot_saliva.svg", plot = rda_result, device = "svg", width = 10, height = 8)
#############

####################################################################################
############################ DIFFERENTIAL ABUNDANCE ANALYSIS ############################
####################################################################################
library(Maaslin2)
df_input_data = read.table(file = "table_genus.txt", header = TRUE, sep = "\t",
                           row.names = 1,
                           stringsAsFactors = FALSE)
df_input_data[1:5, 1:5]


df_input_metadata = read.table(file= "saliva_maaslin.tsv", 
                               header = TRUE, sep = "\t",
                               row.names = 1,
                               stringsAsFactors = FALSE)
df_input_metadata[1:5, ]
df_input_metadata[1:5, ]

fit_data = Maaslin2(input_data = df_input_data, 
                    input_metadata = df_input_metadata,
                    analysis_method = "NEGBIN",
                    min_prevalence = 0.5,
                    min_abundance = 0.1,
                    normalization = "CSS",
                    transform = "NONE",
                    output = "education_s",
                    fixed_effects = c("education_recode", "age", "sex"),
                    reference = ("education_recode,Tertiary education")
                    
)
fit_data = Maaslin2(input_data = df_input_data, 
                    input_metadata = df_input_metadata,
                    analysis_method = "NEGBIN",
                    min_prevalence = 0.5,
                    min_abundance = 0.1,
                    normalization = "CSS",
                    transform = "NONE",
                    output = "income_s",
                    fixed_effects = c("income.factor", "age", "sex"),
                    reference=("income.factor,Job")
                    
)
                    
)
fit_data = Maaslin2(input_data = df_input_data, 
                    input_metadata = df_input_metadata,
                    analysis_method = "NEGBIN",
                    min_prevalence = 0.5,
                    min_abundance = 0.1,
                    normalization = "CSS",
                    transform = "NONE",
                    output = "dental_caries_s",
                    fixed_effects = c("dental_caries_severe", "age", "Sex")
                    
)

#####################  #####################  ##################### ##################### 
################# Creating a plot Abundance plot from the output of MAASLIN 2 ###############
#####################  #####################  ##################### ##################### 

# Read your CSV file 
edu_data <- read.csv("ma_education_s.csv", stringsAsFactors = FALSE)

# Create the forest plot
forest_plot_education <- ggplot(edu_data, aes(x = coef, y = reorder(feature, coef))) +
  geom_point(size = 3, color = "steelblue") +
  geom_vline(xintercept = 0, linetype = "dotted", color = "black", size = 1) +
  labs(x = "Coefficient", y = "Feature",
       title = "Education Level- Seconday or lower
       (ref: Tertiary education)") +
  theme_minimal(base_size = 10) +
  theme(plot.title = element_text(face = "bold", hjust = 0.5),
        axis.text.y = element_text(face = "bold"))

# Display the plot
print(forest_plot_education)


income_data <- read.csv("ma_income_s.csv", stringsAsFactors = FALSE)

# Create the forest plot
forest_plot_income <- ggplot(income_data, aes(x = coef, y = reorder(feature, coef))) +
  geom_point(size = 3, color = "steelblue") +
  geom_vline(xintercept = 0, linetype = "dotted", color = "black", size = 1) +
  labs(x = "Coefficient", y = "Feature",
       title = "Income Source-Centerlink Payment 
       (ref: Job)") +
  theme_minimal(base_size = 10) +
  theme(plot.title = element_text(face = "bold", hjust = 0.5),
        axis.text.y = element_text(face = "bold"))

# Display the plot
print(forest_plot_income)

caries_data <- read.csv("ma_dentalcaries_s1.csv", stringsAsFactors = FALSE)

# Create the forest plot
forest_plot_caries <- ggplot(caries_data, aes(x = coef, y = reorder(feature, coef))) +
  geom_point(size = 3, color = "steelblue") +
  geom_vline(xintercept = 0, linetype = "dotted", color = "black", size = 1) +
  labs(x = "Coefficient", y = "Feature",
       title = "Dental Caries 
       (ref: No dental caries)") +
  theme_minimal(base_size = 10) +
  theme(plot.title = element_text(face = "bold", hjust = 0.5),
        axis.text.y = element_text(face = "bold"))

# Display the plot
print(forest_plot_caries)
##########
######################################################################
############################### FIGURE 3   #######################
######################################################################
library(cowplot)

# 1) First “panel” with RDA_plot (top) and image_grob (bottom), RDA twice as tall
panel1 <- plot_grid(
  rda_result_s,
  img_grob,
  ncol        = 1,
  rel_heights = c(2.5, 1),
  labels      = c("A", "E"),
  label_size  = 16
)

# 2) Second “panel”:
#    Top row: three forest plots C–E
panel2_top <- plot_grid(
  forest_plot_education, forest_plot_income, forest_plot_caries,
  ncol       = 3,
  labels     = c("B", "C", "D"),
  label_size = 16
)
#    Bottom row: two fa plots F–G, plus one blank slot
panel2_bottom <- plot_grid(
  Fp2, Fp1, NULL,
  ncol       = 3,
  labels     = c("F", "G", ""),
  label_size = 16
)
panel2 <- plot_grid(
  panel2_top,
  panel2_bottom,
  ncol        = 1,
  rel_heights = c(2, 1)
)

# 3) Combine panel1 and panel2 side‐by‐side
Figure_3 <- plot_grid(
  panel1,
  panel2,
  ncol        = 2,
  rel_widths  = c(1, 1)  # make the forest/fa panel a bit wider
)

# 4) Display and save
print(Figure_3)
Figure_3 <- ggdraw() + draw_plot(Figure_3) + 
  theme(plot.background = element_rect(fill = "white", color = "white"))
ggsave("Figure_3.svg",
       plot   = Figure_3,
       device = "svg",
       width  = 24,
       height = 8,
       bg     = "white")

