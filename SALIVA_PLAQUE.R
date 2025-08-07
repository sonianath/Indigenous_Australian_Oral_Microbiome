############ SOCIOBIOME INFLUENCES ORAL MICROBIOME AMONG INDIGENOUS AUSTRALIANS  #######################
#title: "ORAL MICROBIOME PLAQUE AND SALIVA SAMPLE ANALYSIS"
#author: "Sonia Nath"
#date 01/02/25

#Clear existing data and graphics
rm(list=ls())
graphics.off()

setwd("~/DCP_analysis_2025/R_analysis")

#Library the packages
library(DECIPHER) # This package will help in importing, maintaining, analyzing, manipulating, and exporting a massive amount of sequences.

library(DESeq2) # This package will help analyze "differential expression" in the microbiota alongside phyloseq

library(ggplot2) # Graphing package used in phyloseq. To edit the default setting of a plot, you need to use functions in this package.

library(phyloseq) # The phyloseq package seeks to address issues with multiple microbiome analysis packages by providing a set of functions that internally manage the organizing, linking, storing, and analyzing of phylogenetic sequencing data. In general, this package is used for UniFrac analyses.

library(plotly) # A package to create interactive web graphics of use in 3D plots

library(vegan) # The vegan package provides tools for descriptive community ecology. It has most basic functions of diversity analysis, community ordination and dissimilarity analysis. In general, this package is used for Bray-Curtis and Jaccard analyses.

library(tidyverse) # This package is designed to make it easy to install and load multiple 'tidyverse' packages in a single step

library(adespatial) # Tools for the multiscale spatial analysis of multivariate data

library(devtools) # Make package development easier by providing R functions that simplify and expedite common tasks

library(qiime2R) # A package for importing qiime artifacts into an R session

library(microbiome) # Data analysis and visualization

library(grid) # support data visualization

library(gridExtra)  # support data visualization

library(knitr) # Provides a general-purpose tool for dynamic report generation in R using Literate Programming techniques.

library(png) # Figure download

library("ggdendro") #set of tools for dendrograms and tree plots using 'ggplot2'

library(ggpubr) # publication quality figures, based on ggplot2

library(RColorBrewer) # nice color options

library(DT) #for interactive tables

library(reshape2)

library(scales)

library(data.table)

library()




####################################
####Creating a phyloseq object#####
###################################


physeq <- qza_to_phyloseq(
  features = "table.qza",
  tree = "rooted_tree.qza",
  taxonomy = "taxonomy.qza",
  metadata = "metadata_df.tsv" # this one has saliva+ plaque
)

physeq
###########
ps<- physeq
#############################

###Summarising the phyloseq object
summarize_phyloseq(physeq) #gives the brief summary of the samples and the data

summary(sample_sums(physeq)) #fives the min, max, median, mean for the reads

#Assessing the phyloseq object
ntaxa(physeq) # gives the number of ASVs #1927
nsamples(physeq) #number of samples
sample_names(physeq)[1:5] #overview of sample names 
rank_names(physeq)  #Rank names
sample_variables(physeq)  # the variables in the metadata

otu_table(physeq)[1:5, 1:5] ## the feature table 

tax_table(physeq)[1:5, 1:4]  # the taxonomy table

## Check the data
ps1<- physeq    #creating a copy of the original phyloseq object
#########################################################
################# Filtering Steps ###################
##########STEP 1 ###################
######################################
##Removing ASVs with zero count
any(taxa_sums(ps1) == 0) # check if any ASVs are not present in any samples
#TRUE
ps1a <- prune_taxa(taxa_sums(ps1) > 0, ps1)
# check again if any OTUs are not present in any samples
any(taxa_sums(ps1a) == 0) ### Should be false this time
ntaxa(ps1a) #1815
##########

taxa_abundance <- data.frame(Abundance = taxa_sums(ps1a))

ggplot(taxa_abundance, aes(x = Abundance)) +
  geom_histogram(bins = 50, fill = "steelblue", alpha = 0.7) +
  theme_minimal() +
  labs(title = "Distribution of OTU Abundance", x = "Abundance (Read Counts)", y = "Number of OTUs") +
  scale_x_log10()  # Log scale for better visibility
######################################
#########STEP 2###################
#######Prevalence Filtering to 5%  ##############
prevalence <- apply(otu_table(ps1a), 1, function(x) sum(x > 0)) / nsamples(ps1a)
ps1a <- prune_taxa(prevalence > 0.05, ps1a)  # Keeping ASVs found in >5% of samples,removes taxa present in fewer than 5 samples
ntaxa(ps1a) #657
ntaxa(ps1) - ntaxa(ps1a) #1270 removed

######Step 3#########################
######. Abundance Threshold Filtering #########
ps1a <- prune_taxa(taxa_sums(ps1a) > 10, ps1a) 
ntaxa(ps1a) #657  Removes ASV with a total abundance below 10 reads( all samples sum should be 10)

######Step 4#########
### Removing contaminants-- Choloroplast and Mitochrondria #######
ps1a <- subset_taxa(ps1a,Class!="c__Chloroplast")
ps1a <- subset_taxa(ps1a,Order!="o__Mitochondria")
ntaxa(ps1a) ##650

###############################################

###In the next step we are sorting the samples
sort(sample_sums(ps1a)) ##showing high read depth close 12k
summary(sample_sums(ps1a)) #fives the min, max, median, mean for the reads


##########################################
################### Alpha Diversity ###################
#########################################################
symnum.args <- list(
  cutpoints = c(0, 0.0001, 0.001, 0.01, 0.05, 1),
  symbols = c("****", "***", "**", "*", "ns")
)

sample_data(ps1)$Sample_Type <- as.factor(sample_data(ps1)$Sample_Type)

# Get the levels of the dental_caries factor
group_levels <- levels(sample_data(ps1)$Sample_Type)
comps <- combn(group_levels, 2, simplify = FALSE)
print(comps)

p1 <- plot_richness(ps1, x = "Sample_Type", measures = c("Observed", "Shannon"), 
                    color = "Sample_Type") +
  geom_violin(aes(fill = Sample_Type), 
              color = "black", alpha = 0.6, width = 0.7, 
              draw_quantiles = c(0.25, 0.5, 0.75)) +  # Violin plot with enhanced visibility
  geom_jitter(aes(color = Sample_Type), 
              position = position_jitter(width = 0.15, height = 0), 
              size = 2, alpha = 0.7) +  # Improved jitter with reduced overlap
  scale_fill_manual(values = c("Plaque" = "#D55E00", "Saliva" = "#0072B2")) +  # Custom fill colors
  scale_color_manual(values = c("Plaque" = "#D55E00", "Saliva" = "#0072B2")) +  # Custom jitter colors
  labs(x = "Sample Type", y = "Alpha Diversity Measures") +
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
####################################################
############### Setting up for Microviz package###########
###################################################
library(phyloseq)
library(ggplot2)
library(microViz)

##Fixing the tables
tax_table(ps1a) %>% head(3)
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
ps3 %>% tax_fix(unknowns = c("uncultured"))
phyloseq_validate(ps3)

ps3 <- ps3 %>% tax_fix(unknowns = c("uncultured"))
#####################  #####################  ##################### 
################# Creating Beta diversity plot ###############
#####################  #####################  ##################### 
b1<- ps3%>%
  tax_agg(rank = "Genus") %>%
  dist_calc(dist = "aitchison") %>%
  ord_calc(method = "NMDS") %>%
  ord_plot(alpha = 0.6, size = 4, color = "Sample_Type") +
  theme_classic(12) +
  coord_fixed(0.7) +
  stat_ellipse(aes(color = Sample_Type)) +
  scale_color_brewer(palette = "Set1")

#####################  #####################  ##################### 
################# PERMANOVA  ###############
#####################  #####################  ##################### 
# calculate distances
aitchison_dists <- ps3 %>%
  tax_transform("identity", rank = "Genus") %>%
  dist_calc("aitchison")


aitchison_dists %>%
  dist_permanova(
    seed = 1234, 
    n_processes = 2, n_perms = 999, 
    variables = "Sample_Type")

#####################  #####################  ##################### 
################# Bar Plot  ###############
#####################  #####################  ##################### 
c1<- ps3 %>%
  comp_barplot(
    tax_level = "Genus", n_taxa = 12, facet_by = "Sample_Type",
    label = NULL
  ) +
  coord_flip() +
  theme(axis.ticks.y = element_blank())

#####################  #####################  ##################### 
################# CORE MICROBIOME ANALYSIS  ###############
################# VENN DIAGRAMS ##################################
#####################  #####################  ##################### 
# Load required libraries
library(phyloseq)
library(dplyr)
library(VennDiagram)
library(grid)

############################
# Step 1: Subset and Aggregate
############################

# Subset ps1a by sample type
ps_saliva <- subset_samples(ps1a, Sample_Type == "Saliva")
ps_plaque <- subset_samples(ps1a, Sample_Type == "Plaque")

# Collapse data to the genus level
ps_saliva_genus <- tax_glom(ps_saliva, taxrank = "Genus")
ps_plaque_genus  <- tax_glom(ps_plaque, taxrank = "Genus")

# Replace ASV/OTU names with the actual Genus names, ensuring uniqueness
taxa_names(ps_saliva_genus) <- make.unique(as.character(tax_table(ps_saliva_genus)[, "Genus"]))
taxa_names(ps_plaque_genus)  <- make.unique(as.character(tax_table(ps_plaque_genus)[, "Genus"]))

############################
# Step 2: Define Core Taxa Function and Identify Core Genera
############################

# Define a function to identify core taxa: taxa present in at least 'prev_cutoff' fraction of samples 
# with counts > 'min_abundance'
find_core_taxa <- function(ps_obj, prev_cutoff = 0.8, min_abundance = 5) {
  otu_mat <- as(otu_table(ps_obj), "matrix")
  if (!taxa_are_rows(ps_obj)) {
    otu_mat <- t(otu_mat)
  }
  # Calculate prevalence: fraction of samples with counts > min_abundance
  taxon_prevalence <- apply(otu_mat, 1, function(x) sum(x > min_abundance)) / nsamples(ps_obj)
  core_taxa <- names(taxon_prevalence[taxon_prevalence >= prev_cutoff])
  return(core_taxa)
}

# Identify core genera for Saliva and Plaque
core_saliva <- find_core_taxa(ps_saliva_genus, prev_cutoff = 0.8, min_abundance = 5)
core_plaque <- find_core_taxa(ps_plaque_genus, prev_cutoff = 0.8, min_abundance = 5)

# Determine unique and shared core genera
unique_saliva <- setdiff(core_saliva, core_plaque)
unique_plaque <- setdiff(core_plaque, core_saliva)
shared <- intersect(core_saliva, core_plaque)

############################
# Step 3: Save the Core Taxa Lists as a CSV File
############################

# To save the lists in columns, pad each with NAs so they have equal length
max_len <- max(length(unique_saliva), length(unique_plaque), length(shared))
unique_saliva_pad <- c(unique_saliva, rep(NA, max_len - length(unique_saliva)))
unique_plaque_pad <- c(unique_plaque, rep(NA, max_len - length(unique_plaque)))
shared_pad <- c(shared, rep(NA, max_len - length(shared)))

result_df <- data.frame(
  Unique_Saliva = unique_saliva_pad,
  Unique_Plaque = unique_plaque_pad,
  Shared = shared_pad,
  stringsAsFactors = FALSE
)

# Save the result as a CSV file
write.csv(result_df, file = "core_microbiome_overlap.csv", row.names = FALSE)
print(result_df)

############################
# Step 4: Create the Venn Diagram
############################

text_saliva <- paste("Count:", length(unique_saliva), "\n", paste(unique_saliva, collapse = "\n"))
text_plaque <- paste("Count:", length(unique_plaque), "\n", paste(unique_plaque, collapse = "\n"))
text_shared <- paste("Count:", length(shared), "\n", paste(shared, collapse = "\n"))



# Draw the base Venn diagram without default numbers
venn_base <- draw.pairwise.venn(
  area1 = length(core_saliva),
  area2 = length(core_plaque),
  cross.area = length(shared),
  category = c("Saliva", "Plaque"),
  fill = c("#D55E00", "#0072B2"),
  alpha = rep(0.8, 2),      # Provide alpha value for both circles
  cat.cex = 1.5,
  cex = 0,                 # Hide default numeric labels
  ind = FALSE,
  print.mode = "raw"
)

# Create text grobs for each region
tg_saliva <- textGrob(text_saliva, x = 0.17, y = 0.5, gp = gpar(fontsize = 10, col = "black"))
tg_plaque <- textGrob(text_plaque, x = 0.73, y = 0.5, gp = gpar(fontsize = 10, col = "black"))
tg_shared <- textGrob(text_shared, x = 0.5, y = 0.65, gp = gpar(fontsize = 10, col = "black"))

# Combine the Venn diagram and text grobs into one object
v1 <- grobTree(venn_base, tg_saliva, tg_plaque, tg_shared)

# To display the combined diagram:
grid.newpage()
grid.draw(v1)
#####################  #####################  ##################### 
################# Differential Abundance Analysis ###############
#####################  #####################  ##################### 
library(Maaslin2)
df_input_data = read.table(file = "table_genus.txt", header = TRUE, sep = "\t",
                           row.names = 1,
                           stringsAsFactors = FALSE)
df_input_data[1:5, 1:5]
df_input_metadata = read.table(file= "meta_phy.tsv", header = TRUE, sep = "\t",
                               row.names = 1,
                               stringsAsFactors = FALSE)
df_input_metadata[1:5, ]

fit_data = Maaslin2(input_data = df_input_data, 
                    input_metadata = df_input_metadata,
                    analysis_method = "NEGBIN",
                    min_prevalence = 0.5,
                    min_abundance = 0.1,
                    normalization = "CSS",
                    transform = "NONE",
                    output = "neg-csffs",
                    fixed_effects = c("Sample_Type", "age", "Sex")
)

#####################  #####################  ##################### ##################### 
################# Creating a plot Abundanve plot from the output of MAASLIN 2 ###############
#####################  #####################  ##################### ##################### 
# Load required libraries
# Read the CSV file
data <- read.csv("mas_da.csv")

# Arrange the data by sample type (value) and then by coefficient
data <- data %>%
  arrange(value, coef)

da_plot <- ggplot(data, aes(x = coef, y = reorder(feature, coef), color = value)) +
  geom_point(size = 3) +  # Plot the coefficient as a point
  # Add dummy horizontal error bars (adjust the 0.1 if you have actual CI data)
  geom_errorbarh(aes(xmin = coef - 0.1, xmax = coef + 0.1), height = 0.2, color = "grey50") +
  facet_wrap(~ value, scales = "free_y") +  # Create separate panels for Plaque and Saliva
  labs(
    x = "Coefficient",
    y = "Taxa"
  ) +
  scale_color_manual(values = c("Plaque" = "#D55E00", "Saliva" = "#0072B2")) +
  theme_minimal(base_size = 14) +
  theme(
    axis.text.y = element_text(size = 10),
    axis.text.x = element_text(size = 10),
    axis.title.y = element_text(size = 12),
    axis.title.x = element_text(size = 12),
    legend.position = "none",
    plot.title = element_blank()  # Remove the title
  )

# Display the plot
print(da_plot)

#####################  #####################  ##################### ##################### 
################# FIGURE 1  ###############
#####################  #####################  ##################### ##################### 
#combine
# Alpha Diversity p1
# Beta diversity b1
#Bar plot c1
# Venn diagram v1
#da_plot

library(cowplot)
library(ggplot2)

# Left panel: Combine c1 (barplots) and da_plot (differential abundance plot) vertically
right_panel <- plot_grid(
  c1, da_plot,
  ncol = 1,
  rel_heights = c(1, 1),  # Adjust relative heights as needed
  labels = c("D", "E"),
  label_size = 16
)

# Create the bottom row with b1 and v1 side by side.
bottom_panel <- plot_grid(
  b1, ggdraw(v1),
  ncol = 2,
  rel_widths = c(2.5, 0.8),
  labels = c("B", "C"),
  label_size = 16
)

# Combine p1 (top) with the bottom row (b1 and v1 side by side) in one column.
left_panel <- plot_grid(
  p1, bottom_panel,
  ncol = 1,
  rel_heights = c(1, 1),
  labels = c("A", ""),  # Only label p1 as "C"; bottom row labels already provided
  label_size = 16
)

# Display the right panel (for testing)
print(left_panel)


# Combine the two panels side by side
final_figure <- plot_grid(
  left_panel, right_panel,
  ncol = 2,
  rel_widths = c(1, 1)
)


# Print the final figure
print(final_figure)

# Load the svglite package
library(svglite)

# Open an SVG device, print the plot, then close the device
svglite("Figure1.svg", width = 16, height = 8)
print(final_figure)
dev.off()



