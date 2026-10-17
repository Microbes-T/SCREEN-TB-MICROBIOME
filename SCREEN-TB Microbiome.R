#SCREEN-TB Microbiome 
#Set working directory

#Load Packages
library(phyloseq)
library(qiime2R)
library(DESeq2)
library(vegan)
library(permute)
library(lme4)
library(lmerTest)
library(emmeans)
library(ggplot2)
library(ggpubr)
library(ggrepel)
library(dplyr)
library(tidyr)

# Create a phyloseq using QIIME2 artifacts 
phyloseq<-qza_to_phyloseq("table.qza","rooted tree.qza","taxonomy.qza", "map.r.txt")

# Give a colnames to separate different taxonomic levels
colnames(tax_table(phyloseq))=c("Domain", "Phylum", "Class", "Order", "Family", "Genus","Species")

#Quality Control
ntaxa(phyloseq)
nsamples(phyloseq)
colnames(sample_data(phyloseq))

# Subset samples
physeq=subset_samples(phyloseq, Arm  %in% c("Controls","Cases"))
nsamples(physeq)

#Remove taxa with 0 abundance
otu.table = subset_taxa(physeq, rowSums(otu_table(physeq)) != 0)
ntaxa(otu.table)

#Add participant ID (PID) taken from the start of the sample name
sample_data(otu.table)$PID <- sub("^([A-Za-z]+[0-9]+).*$", "\\1", sample_names(otu.table))

# To normalize data you need to set a function # Skip normalization for DESeq2
normalizeSample = function(x) {
  x/sum(x)
}
otu.relative.table = transformSampleCounts(otu.table, normalizeSample)

# Create genus and species tables 
Genus.rel.table = tax_glom(otu.relative.table, taxrank = "Genus")
Species.rel.table = tax_glom(otu.relative.table, taxrank = "Species")

#Function for geometric means (used by DESeq2 below)
gm_mean = function(x, na.rm=TRUE){ exp(sum(log(x[x > 0]), na.rm=na.rm) / length(x))}

#Theme used for all plots
theme.pub <- theme_bw() +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major = element_blank(),
        axis.title = element_text(size = 10),
        axis.text = element_text(size = 8, colour = "black"),
        legend.position = "none")

######################## Alpha Diversity ##########################################

#Calculate diversity
alpha_div <- estimate_richness(otu.table, measures=c("Observed","Chao1","Shannon"))

#estimate_richness changes the sample names (dashes become dots), so put the original names back
rownames(alpha_div) <- sample_names(otu.table)

#Merge diversity with metadata
alpha.df <- merge(alpha_div, data.frame(sample_data(otu.table)), by = "row.names")
colnames(alpha.df)[colnames(alpha.df)=="Row.names"] <- "SampleID"

#Save csv file
write.csv(alpha.df, file="alpha_diversity.csv", row.names = FALSE)

###### Anchors (URT vs LRT vs Sputum)

#Subset
#Subset for controls next
alpha.cases = subset(alpha.df, Arm == "Cases" & Anchor %in% c("URT","LRT","Sputum"))
alpha.cases$Anchor <- factor(alpha.cases$Anchor, levels = c("URT","LRT","Sputum"))
nrow(alpha.cases)

#Linear mixed model)
model.cases <- lmer(Shannon ~ Anchor + (1 | PID) + (1 | PID:Anchor), data = alpha.cases)

#Check if the model is singular
isSingular(model.cases, tol = 1e-4)
#model.cases <- lmer(Shannon ~ Anchor + (1 | PID), data = alpha.cases)

#Overall test for Anchor
anova(model.cases)

#Pairwise comparisons between anchors (Holm adjusted)
pairs.cases <- as.data.frame(pairs(emmeans(model.cases, ~ Anchor), adjust = "holm"))
pairs.cases

#Table of p values for the plot (order is URT-LRT, URT-Sputum, LRT-Sputum)
pvals.cases <- data.frame(group1 = c("URT","URT","LRT"),
                          group2 = c("LRT","Sputum","Sputum"),
                          p = format.pval(pairs.cases$p.value, digits = 2),
                          y.position = max(alpha.cases$Shannon) * c(1.05, 1.13, 1.21))

#Plot
pdf("alpha_diversity_cases.pdf", height = 3, width = 3)
ggplot(alpha.cases, aes(x = Anchor, y = Shannon, fill = Anchor)) +
  geom_violin(alpha = 0.6, width = 0.8, trim = FALSE) +
  geom_boxplot(alpha = 0.8, width = 0.2, outlier.shape = NA) +
  geom_jitter(width = 0.1, alpha = 0.5, size = 1.5, colour = "grey30") +
  scale_fill_manual(values = c("URT"="#F2AF88","LRT"="#54A1BF","Sputum"="#858C74")) +
  stat_pvalue_manual(pvals.cases, label = "p", tip.length = 0.02, size = 3.5) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.25))) +
  xlab("Anchor") + ylab("Shannon index") +
  theme.pub
dev.off()

###### BALF and PSB (Involved vs. Uninvolved)

#Subset
#Subset for PSB next
alpha.balf = subset(alpha.df, Pairs == "Yes" & Specific_Sample_Type %in% c("Cases Involved BALF","Cases Uninvolved BALF"))
alpha.balf$Status <- ifelse(grepl("Uninvolved", alpha.balf$Specific_Sample_Type), "Uninvolved", "Involved")
alpha.balf$Status <- factor(alpha.balf$Status, levels = c("Uninvolved","Involved"))
table(alpha.balf$Status)

#Put involved and uninvolved side by side for each pair
involved.balf = alpha.balf[alpha.balf$Status == "Involved", c("Pairs_DESeq2","Shannon")]
uninvolved.balf = alpha.balf[alpha.balf$Status == "Uninvolved", c("Pairs_DESeq2","Shannon")]
paired.balf <- merge(involved.balf, uninvolved.balf, by = "Pairs_DESeq2", suffixes = c(".Involved",".Uninvolved"))

#Number of complete pairs
nrow(paired.balf)

#Paired Wilcoxon test
wilcox.balf <- wilcox.test(paired.balf$Shannon.Involved, paired.balf$Shannon.Uninvolved, paired = TRUE)
wilcox.balf

#Plot
pdf("paired_alpha_BALF.pdf", height = 3, width = 3)
ggplot(alpha.balf, aes(x = Status, y = Shannon)) +
  geom_line(aes(group = Pairs_DESeq2), colour = "grey60", alpha = 0.5, linewidth = 0.5) +
  geom_point(aes(colour = Status), size = 3, alpha = 0.8) +
  scale_colour_manual(values = c("Involved"="#FCC052","Uninvolved"="#5CB0FC")) +
  stat_summary(fun = mean, geom = "point", shape = 18, size = 4, colour = "black") +
  stat_summary(fun = mean, geom = "line", aes(group = 1), colour = "black", linewidth = 1, linetype = "dashed") +
  annotate("text", x = 1.5, y = max(alpha.balf$Shannon) * 1.05,
           label = paste0("p = ", sprintf("%.4f", wilcox.balf$p.value)), size = 4, fontface = "italic") +
  xlab(NULL) + ylab("Shannon index") +
  theme.pub
dev.off()

###### BALF (Controls vs. Involved vs. Uninvolved)

#Subset
alpha.balf3 = subset(alpha.df, Specific_Sample_Type %in% c("Controls BALF","Cases Involved BALF","Cases Uninvolved BALF"))
alpha.balf3$Group <- ifelse(alpha.balf3$Specific_Sample_Type == "Controls BALF", "Controls",
                            ifelse(alpha.balf3$Specific_Sample_Type == "Cases Involved BALF", "Involved", "Uninvolved"))
alpha.balf3$Group <- factor(alpha.balf3$Group, levels = c("Controls","Uninvolved","Involved"))
table(alpha.balf3$Group)

#Kruskal-Wallis test
kruskal.test(Shannon ~ Group, data = alpha.balf3)

#Pairwise Wilcoxon tests (Bonferroni)
pairwise.wilcox.test(alpha.balf3$Shannon, alpha.balf3$Group, p.adjust.method = "bonferroni")

#Plot
pdf("unpaired_alpha_BALF.pdf", height = 3, width = 3)
ggplot(alpha.balf3, aes(x = Group, y = Shannon, fill = Group)) +
  geom_violin(alpha = 0.6, width = 0.8, trim = FALSE) +
  geom_boxplot(alpha = 0.8, width = 0.2, outlier.shape = NA) +
  geom_jitter(width = 0.1, alpha = 0.5, size = 1.5, colour = "grey30") +
  scale_fill_manual(values = c("Involved"="#FCC052","Uninvolved"="#5CB0FC","Controls"="#E89DFD")) +
  stat_compare_means(comparisons = list(c("Controls","Involved"), c("Controls","Uninvolved"), c("Uninvolved","Involved")),
                     method = "wilcox.test", label = "p.format", tip.length = 0.02, step.increase = 0.12, size = 3.5) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.20))) +
  xlab(NULL) + ylab("Shannon index") +
  theme.pub
dev.off()

######################## Beta Diversity ##########################################

###### Cases: Anchors

#Subset
#Subset for controls next
sub_otu.relative.table=subset_samples(Species.rel.table, Arm  %in% c("Cases"))
sub_otu.relative.table=subset_samples(sub_otu.relative.table, Anchor  %in% c("URT","LRT","Sputum"))
nsamples(sub_otu.relative.table)
length(unique(sample_data(sub_otu.relative.table)$PID))

#Create a distance matrix
vegdist <- phyloseq::distance(sub_otu.relative.table, "bray")

#Formulate principal component co-ordinates for PCOA plot, k as the choice of PCs
CmdScale <- cmdscale(vegdist, k = 10)

#Calculate sample variance for each PC
vars.bray <- apply(CmdScale, 2, var)

#Convert the variance to percentage
percentVar.bray <- round(100 * (vars.bray/sum(vars.bray)), 1)

#Merge PC Data with MetaData
Results.bray <- merge(x = CmdScale, y = data.frame(sample_data(sub_otu.relative.table)), by = "row.names")

#Rename Variables for PC1 and PC2
colnames(Results.bray)[colnames(Results.bray)=="V1"] <- "PC1"
colnames(Results.bray)[colnames(Results.bray)=="V2"] <- "PC2"
colnames(Results.bray)[colnames(Results.bray)=="Row.names"] <- "name"

#Calculate the Centroid Value
centroids.bray <- aggregate(cbind(PC1,PC2)~ Anchor,data= Results.bray, mean)

#Merge the Centroid Data into the PCOA Data
New.Results.bray <- merge(Results.bray,centroids.bray,by="Anchor",suffixes=c("",".centroid"))

#Pairwise Permanova, permutations restricted within participant (blocks = PID)
#Subset samples based on groups
URT.LRT = subset_samples(sub_otu.relative.table, Anchor  %in% c("URT","LRT"))
URT.Sputum = subset_samples(sub_otu.relative.table, Anchor  %in% c("URT","Sputum"))
LRT.Sputum = subset_samples(sub_otu.relative.table, Anchor  %in% c("LRT","Sputum"))

#URT vs LRT
otu.URT.LRT <- phyloseq::distance(URT.LRT, "bray")
perm.URT.LRT <- how(nperm = 999, blocks = factor(sample_data(URT.LRT)$PID))
permanova.URT.LRT <- adonis2(otu.URT.LRT ~ Anchor, data = data.frame(sample_data(URT.LRT)), permutations = perm.URT.LRT)
permanova.URT.LRT

#Number of participants with both samples
sum(rowSums(table(sample_data(URT.LRT)$PID, sample_data(URT.LRT)$Anchor) > 0) == 2)
p.URT.LRT <- permanova.URT.LRT$`Pr(>F)`[1]

#URT vs Sputum
otu.URT.Sputum <- phyloseq::distance(URT.Sputum, "bray")
perm.URT.Sputum <- how(nperm = 999, blocks = factor(sample_data(URT.Sputum)$PID))
permanova.URT.Sputum <- adonis2(otu.URT.Sputum ~ Anchor, data = data.frame(sample_data(URT.Sputum)), permutations = perm.URT.Sputum)
permanova.URT.Sputum
sum(rowSums(table(sample_data(URT.Sputum)$PID, sample_data(URT.Sputum)$Anchor) > 0) == 2)
p.URT.Sputum <- permanova.URT.Sputum$`Pr(>F)`[1]

#LRT vs Sputum
otu.LRT.Sputum <- phyloseq::distance(LRT.Sputum, "bray")
perm.LRT.Sputum <- how(nperm = 999, blocks = factor(sample_data(LRT.Sputum)$PID))
permanova.LRT.Sputum <- adonis2(otu.LRT.Sputum ~ Anchor, data = data.frame(sample_data(LRT.Sputum)), permutations = perm.LRT.Sputum)
permanova.LRT.Sputum
sum(rowSums(table(sample_data(LRT.Sputum)$PID, sample_data(LRT.Sputum)$Anchor) > 0) == 2)
p.LRT.Sputum <- permanova.LRT.Sputum$`Pr(>F)`[1]

#Text for the plot
permanova.text <- paste0("PERMANOVA (pairwise):\n",
                         "URT vs LRT: p = ", sprintf("%.3f", p.URT.LRT), "\n",
                         "URT vs Sputum: p = ", sprintf("%.3f", p.URT.Sputum), "\n",
                         "LRT vs Sputum: p = ", sprintf("%.3f", p.LRT.Sputum))

#PCOA Plot
pdf("beta_diversity_cases.pdf", height = 4, width = 4)
ggplot(New.Results.bray, aes(PC1, PC2, color= Anchor)) +
  stat_ellipse(type = "norm", level = 0.95, linetype = "dashed", linewidth = 0.8) +
  geom_segment(aes(x=PC1.centroid, y=PC2.centroid, xend=PC1, yend=PC2), alpha = 0.3, linewidth = 0.3) +
  geom_point(size = 3, alpha = 0.8) +
  geom_label_repel(data = centroids.bray, aes(x=PC1, y=PC2, label=Anchor), size = 4, fontface = "bold", fill = "white", alpha = 0.8, show.legend = FALSE) +
  annotate("text", x = Inf, y = -Inf, label = permanova.text, hjust = 1.1, vjust = -0.3, size = 3, fontface = "italic") +
  scale_color_manual(values = c("URT"="#F2AF88","LRT"="#54A1BF","Sputum"="#858C74")) +
  xlab(paste0("PC1 (",percentVar.bray[1],"% variance)")) +
  ylab(paste0("PC2 (",percentVar.bray[2],"% variance)")) +
  theme.pub
dev.off()

###### BALF and PSB (Involved vs. Uninvolved)

#Subset
#Subset for PSB next 
sub_otu.relative.table=subset_samples(Genus.rel.table, Arm  %in% c("Cases"))
sub_otu.relative.table=subset_samples(sub_otu.relative.table, Pairs  %in% c("Yes"))
sub_otu.relative.table=subset_samples(sub_otu.relative.table, Specific_Sample_Type  %in% c("Cases Involved BALF","Cases Uninvolved BALF"))
sample_data(sub_otu.relative.table)$Status <- ifelse(grepl("Uninvolved", sample_data(sub_otu.relative.table)$Specific_Sample_Type), "Uninvolved", "Involved")
nsamples(sub_otu.relative.table)

#Create a distance matrix
vegdist <- phyloseq::distance(sub_otu.relative.table, "bray")

#Permanova, permutations restricted within each pair (blocks = Pairs_DESeq2)
perm.pairs <- how(nperm = 999, blocks = factor(sample_data(sub_otu.relative.table)$Pairs_DESeq2))
permanova.pairs <- adonis2(vegdist ~ Status, data = data.frame(sample_data(sub_otu.relative.table)), permutations = perm.pairs)
permanova.pairs
p.pairs <- permanova.pairs$`Pr(>F)`[1]

#Formulate principal component co-ordinates for PCOA plot
CmdScale <- cmdscale(vegdist, k = 2)

#Calculate sample variance for each PC
vars.bray <- apply(CmdScale, 2, var)

#Convert the variance to percentage
percentVar.bray <- round(100 * (vars.bray/sum(vars.bray)), 1)

#Merge PC Data with MetaData
Results.bray <- merge(x = CmdScale, y = data.frame(sample_data(sub_otu.relative.table)), by = "row.names")
colnames(Results.bray)[colnames(Results.bray)=="V1"] <- "PC1"
colnames(Results.bray)[colnames(Results.bray)=="V2"] <- "PC2"

#PCOA Plot (lines join the two lobes of the same participant)
pdf("paired_beta_BALF.pdf", height = 3, width = 3)
ggplot(Results.bray, aes(PC1, PC2)) +
  geom_line(aes(group = Pairs_DESeq2), colour = "black", alpha = 0.5, linewidth = 0.25) +
  stat_ellipse(aes(color = Status), type = "norm", level = 0.95, linetype = "dashed", linewidth = 0.25) +
  geom_point(aes(color = Status), size = 2, alpha = 0.8) +
  scale_color_manual(values = c("Involved"="#FCC052","Uninvolved"="#5CB0FC")) +
  annotate("text", x = Inf, y = -Inf, label = paste0("PERMANOVA p = ", sprintf("%.4f", p.pairs)),
           hjust = 1.1, vjust = -0.5, size = 2, fontface = "italic") +
  xlab(paste0("PC1 (",percentVar.bray[1],"% var)")) +
  ylab(paste0("PC2 (",percentVar.bray[2],"% var)")) +
  theme.pub + theme(legend.position = "bottom")
dev.off()

###### BALF (Controls vs. Involved vs. Uninvolved)

#Subset
sub_otu.relative.table=subset_samples(Genus.rel.table, Specific_Sample_Type  %in% c("Controls BALF","Cases Involved BALF","Cases Uninvolved BALF"))
sample_data(sub_otu.relative.table)$Group <- ifelse(sample_data(sub_otu.relative.table)$Specific_Sample_Type == "Controls BALF", "Controls",
                                                    ifelse(sample_data(sub_otu.relative.table)$Specific_Sample_Type == "Cases Involved BALF", "Involved", "Uninvolved"))
nsamples(sub_otu.relative.table)

#Create a distance matrix
vegdist <- phyloseq::distance(sub_otu.relative.table, "bray")

#Pairwise Permanova
#Subset samples based on groups
Controls.Involved = subset_samples(sub_otu.relative.table, Group  %in% c("Controls","Involved"))
Controls.Uninvolved = subset_samples(sub_otu.relative.table, Group  %in% c("Controls","Uninvolved"))
Involved.Uninvolved = subset_samples(sub_otu.relative.table, Group  %in% c("Involved","Uninvolved"))

#Controls vs Involved (different people, no blocks)
otu.Controls.Involved <- phyloseq::distance(Controls.Involved, "bray")
permanova.ci <- adonis2(otu.Controls.Involved ~ Group, data = data.frame(sample_data(Controls.Involved)))
permanova.ci
p.ci <- permanova.ci$`Pr(>F)`[1]

#Controls vs Uninvolved (different people, no blocks)
otu.Controls.Uninvolved <- phyloseq::distance(Controls.Uninvolved, "bray")
permanova.cu <- adonis2(otu.Controls.Uninvolved ~ Group, data = data.frame(sample_data(Controls.Uninvolved)))
permanova.cu
p.cu <- permanova.cu$`Pr(>F)`[1]

#Involved vs Uninvolved (same people, blocks = PID)
otu.Involved.Uninvolved <- phyloseq::distance(Involved.Uninvolved, "bray")
perm.iu <- how(nperm = 999, blocks = factor(sample_data(Involved.Uninvolved)$PID))
permanova.iu <- adonis2(otu.Involved.Uninvolved ~ Group, data = data.frame(sample_data(Involved.Uninvolved)), permutations = perm.iu)
permanova.iu
p.iu <- permanova.iu$`Pr(>F)`[1]

#Formulate principal component co-ordinates for PCOA plot
CmdScale <- cmdscale(vegdist, k = 2)

#Calculate sample variance for each PC
vars.bray <- apply(CmdScale, 2, var)

#Convert the variance to percentage
percentVar.bray <- round(100 * (vars.bray/sum(vars.bray)), 1)

#Merge PC Data with MetaData
Results.bray <- merge(x = CmdScale, y = data.frame(sample_data(sub_otu.relative.table)), by = "row.names")
colnames(Results.bray)[colnames(Results.bray)=="V1"] <- "PC1"
colnames(Results.bray)[colnames(Results.bray)=="V2"] <- "PC2"

#Calculate the Centroid Value
centroids.bray <- aggregate(cbind(PC1,PC2)~ Group,data= Results.bray, mean)

#Merge the Centroid Data into the PCOA Data
New.Results.bray <- merge(Results.bray,centroids.bray,by="Group",suffixes=c("",".centroid"))

#Text for the plot
permanova.text <- paste0("PERMANOVA:\nCtrl vs Inv: p = ", sprintf("%.3f", p.ci),
                         "\nCtrl vs Uninv: p = ", sprintf("%.3f", p.cu),
                         "\nInv vs Uninv: p = ", sprintf("%.3f", p.iu))

#PCOA Plot
pdf("unpaired_beta_BALF.pdf", height = 3, width = 3)
ggplot(New.Results.bray, aes(PC1, PC2, color= Group)) +
  stat_ellipse(type = "norm", level = 0.95, linetype = "dashed", linewidth = 0.25) +
  geom_segment(aes(x=PC1.centroid, y=PC2.centroid, xend=PC1, yend=PC2), alpha = 0.3, linewidth = 0.25) +
  geom_point(size = 1, alpha = 0.8) +
  geom_label_repel(data = centroids.bray, aes(x=PC1, y=PC2, label=Group), size = 3, fontface = "bold", fill = "white", alpha = 0.8, show.legend = FALSE) +
  annotate("text", x = Inf, y = -Inf, label = permanova.text, hjust = 1.1, vjust = -0.3, size = 2, fontface = "italic") +
  scale_color_manual(values = c("Involved"="#FCC052","Uninvolved"="#5CB0FC","Controls"="#E89DFD")) +
  xlab(paste0("PC1 (",percentVar.bray[1],"% var)")) +
  ylab(paste0("PC2 (",percentVar.bray[2],"% var)")) +
  theme.pub
dev.off()

#################### Differential Abundance #######################################

#set your alpha
alpha <- 0.05

#Change "Cases" to "Controls" below (and in the file names) to run the controls

#Subset
physeq.da=subset_samples(phyloseq, Arm  %in% c("Cases"))
otu.table.da = subset_taxa(physeq.da, rowSums(otu_table(physeq.da)) != 0)
sample_data(otu.table.da)$PID <- sub("^([A-Za-z]+[0-9]+).*$", "\\1", sample_names(otu.table.da))
nsamples(otu.table.da)
length(unique(sample_data(otu.table.da)$PID))

#subset otu table to genus level
subset.genus.table = tax_glom(otu.table.da, taxrank = "Genus")

#Keep taxa with more than 1 read in at least 1% of samples
filtered.genus.table = genefilter_sample(subset.genus.table, filterfun_sample(function(x) x > 1), A = 0.01 * nsamples(subset.genus.table))
overall.pruned.genus.table = prune_taxa(filtered.genus.table, subset.genus.table)
ntaxa(overall.pruned.genus.table)

########## URT vs. LRT 

#Subset pruned table
pruned.genus.table = subset_samples(overall.pruned.genus.table, Anchor %in% c("URT","LRT"))

#Keep only participants who gave both samples
pid.table <- table(sample_data(pruned.genus.table)$PID, sample_data(pruned.genus.table)$Anchor)
complete.pids <- rownames(pid.table)[rowSums(pid.table > 0) == 2]
length(complete.pids)
pruned.genus.table = prune_samples(sample_data(pruned.genus.table)$PID %in% complete.pids, pruned.genus.table)
sample_data(pruned.genus.table)$PID <- factor(sample_data(pruned.genus.table)$PID)
nsamples(pruned.genus.table)

#Normalize data
pruned.genus.rel.table = transformSampleCounts(pruned.genus.table, normalizeSample)

#Convert Phyloseq Object to DESEq
diagdds <- phyloseq_to_deseq2(pruned.genus.table, ~ PID + Anchor)

#GeoMeans
geoMeans = apply(counts(diagdds), 1, gm_mean)

# Estimate Size, Dispersion and Variance
diagdds = estimateSizeFactors(diagdds, geoMeans = geoMeans)
diagdds = estimateDispersions(diagdds)

#Drop rows with no data in your comparison variable
diagdds$Anchor <- droplevels(diagdds$Anchor)

#Choose which is the 'control' in your comparison variable
diagdds$Anchor <- relevel(diagdds$Anchor, ref ="URT")

#DESeq Analysis
diagdds<- DESeq(diagdds)

#Output the results from DESeq into a table 
res <- results(diagdds)
resultsNames(diagdds)

# Reorder Results based on FDR
res = res[order(res$padj, na.last = NA), ]

#Get Taxa Names from Phyloseq Object
res = cbind(as(res, "data.frame"), as(tax_table(pruned.genus.table)[rownames(res), ], "matrix"))

#Mean relative abundance in each group
control.pruned.genus.rel.table = subset_samples(pruned.genus.rel.table, Anchor %in% c("URT"))
comparator.pruned.genus.rel.table = subset_samples(pruned.genus.rel.table, Anchor %in% c("LRT"))
res$abundance.control <- rowMeans(data.frame(otu_table(control.pruned.genus.rel.table)))[rownames(res)]
res$abundance.comparator <- rowMeans(data.frame(otu_table(comparator.pruned.genus.rel.table)))[rownames(res)]

#Write Tables to TXT file
write.table(res,file="DESeq2 Anchors Cases (URT vs LRT)_Genus.txt", sep="\t", col.names = NA, row.names = TRUE, quote=FALSE)

#Lollipop plot
#Keep significant genera with a name
res.sig <- res[res$padj < alpha & !is.na(res$Genus), ]
nrow(res.sig)

#Dot size = mean relative abundance in the group where the genus is higher
res.sig$abundance <- ifelse(res.sig$log2FoldChange > 0, res.sig$abundance.comparator, res.sig$abundance.control)

#Colour by direction 
res.sig$colour <- ifelse(res.sig$log2FoldChange > 0, "#54A1BF", "#F2AF88")

#Keep top 30 by absolute fold change, then order by fold change for plotting
res.sig <- head(res.sig[order(-abs(res.sig$log2FoldChange)), ], 30)
res.sig <- res.sig[order(res.sig$log2FoldChange), ]
res.sig$label <- make.unique(as.character(res.sig$Genus))
res.sig$label <- factor(res.sig$label, levels = res.sig$label)

pdf("DESeq2_lollipop_URT_vs_LRT_Cases.pdf", height = 3, width = 3)
ggplot(res.sig, aes(x = log2FoldChange, y = label)) +
  geom_segment(aes(x = 0, xend = log2FoldChange, y = label, yend = label), colour = "grey60", linewidth = 0.4) +
  geom_point(aes(size = abundance * 100), colour = res.sig$colour, alpha = 0.85) +
  geom_vline(xintercept = 0, colour = "grey40", linewidth = 0.3) +
  scale_size_continuous(range = c(1.5, 6), name = "RA (%)") +
  xlab("Log2 Fold Change") + ylab(NULL) +
  theme.pub + theme(axis.text.y = element_text(size = 6), legend.position = "bottom")
dev.off()

########## LRT vs. Sputum 

#Subset pruned table
pruned.genus.table = subset_samples(overall.pruned.genus.table, Anchor %in% c("LRT","Sputum"))

#Keep only participants who gave both samples
pid.table <- table(sample_data(pruned.genus.table)$PID, sample_data(pruned.genus.table)$Anchor)
complete.pids <- rownames(pid.table)[rowSums(pid.table > 0) == 2]
length(complete.pids)
pruned.genus.table = prune_samples(sample_data(pruned.genus.table)$PID %in% complete.pids, pruned.genus.table)
sample_data(pruned.genus.table)$PID <- factor(sample_data(pruned.genus.table)$PID)
nsamples(pruned.genus.table)

#Normalize data
pruned.genus.rel.table = transformSampleCounts(pruned.genus.table, normalizeSample)

#Convert Phyloseq Object to DESEq
diagdds <- phyloseq_to_deseq2(pruned.genus.table, ~ PID + Anchor)

#GeoMeans
geoMeans = apply(counts(diagdds), 1, gm_mean)

# Estimate Size, Dispersion and Variance
diagdds = estimateSizeFactors(diagdds, geoMeans = geoMeans)
diagdds = estimateDispersions(diagdds)

#Drop rows with no data in your comparison variable
diagdds$Anchor <- droplevels(diagdds$Anchor)

#Choose which is the 'control' in your comparison variable
diagdds$Anchor <- relevel(diagdds$Anchor, ref ="Sputum")

#DESeq Analysis
diagdds<- DESeq(diagdds)

#Output the results from DESeq into a table
res <- results(diagdds)
resultsNames(diagdds)

# Reorder Results based on FDR
res = res[order(res$padj, na.last = NA), ]

#Get Taxa Names from Phyloseq Object
res = cbind(as(res, "data.frame"), as(tax_table(pruned.genus.table)[rownames(res), ], "matrix"))

#Mean relative abundance in each group
control.pruned.genus.rel.table = subset_samples(pruned.genus.rel.table, Anchor %in% c("Sputum"))
comparator.pruned.genus.rel.table = subset_samples(pruned.genus.rel.table, Anchor %in% c("LRT"))
res$abundance.control <- rowMeans(data.frame(otu_table(control.pruned.genus.rel.table)))[rownames(res)]
res$abundance.comparator <- rowMeans(data.frame(otu_table(comparator.pruned.genus.rel.table)))[rownames(res)]

#Write Tables to TXT file
write.table(res,file="DESeq2 Anchors Cases (LRT vs Sputum)_Genus.txt", sep="\t", col.names = NA, row.names = TRUE, quote=FALSE)

#Lollipop plot
res.sig <- res[res$padj < alpha & !is.na(res$Genus), ]
nrow(res.sig)
res.sig$abundance <- ifelse(res.sig$log2FoldChange > 0, res.sig$abundance.comparator, res.sig$abundance.control)

#Colour by direction 
res.sig$colour <- ifelse(res.sig$log2FoldChange > 0, "#54A1BF", "#858C74")
res.sig <- head(res.sig[order(-abs(res.sig$log2FoldChange)), ], 30)
res.sig <- res.sig[order(res.sig$log2FoldChange), ]
res.sig$label <- make.unique(as.character(res.sig$Genus))
res.sig$label <- factor(res.sig$label, levels = res.sig$label)

pdf("DESeq2_lollipop_LRT_vs_Sputum_Cases.pdf", height = 3, width = 3)
ggplot(res.sig, aes(x = log2FoldChange, y = label)) +
  geom_segment(aes(x = 0, xend = log2FoldChange, y = label, yend = label), colour = "grey60", linewidth = 0.4) +
  geom_point(aes(size = abundance * 100), colour = res.sig$colour, alpha = 0.85) +
  geom_vline(xintercept = 0, colour = "grey40", linewidth = 0.3) +
  scale_size_continuous(range = c(1.5, 6), name = "RA (%)") +
  xlab("Log2 Fold Change") + ylab(NULL) +
  theme.pub + theme(axis.text.y = element_text(size = 6), legend.position = "bottom")
dev.off()

########## URT vs. Sputum 

#Subset pruned table
pruned.genus.table = subset_samples(overall.pruned.genus.table, Anchor %in% c("URT","Sputum"))

#Keep only participants who gave both samples
pid.table <- table(sample_data(pruned.genus.table)$PID, sample_data(pruned.genus.table)$Anchor)
complete.pids <- rownames(pid.table)[rowSums(pid.table > 0) == 2]
length(complete.pids)
pruned.genus.table = prune_samples(sample_data(pruned.genus.table)$PID %in% complete.pids, pruned.genus.table)
sample_data(pruned.genus.table)$PID <- factor(sample_data(pruned.genus.table)$PID)
nsamples(pruned.genus.table)

#Normalize data
pruned.genus.rel.table = transformSampleCounts(pruned.genus.table, normalizeSample)

#Convert Phyloseq Object to DESEq
diagdds <- phyloseq_to_deseq2(pruned.genus.table, ~ PID + Anchor)

#GeoMeans
geoMeans = apply(counts(diagdds), 1, gm_mean)

# Estimate Size, Dispersion and Variance
diagdds = estimateSizeFactors(diagdds, geoMeans = geoMeans)
diagdds = estimateDispersions(diagdds)

#Drop rows with no data in your comparison variable
diagdds$Anchor <- droplevels(diagdds$Anchor)

#Choose which is the 'control' in your comparison variable
diagdds$Anchor <- relevel(diagdds$Anchor, ref ="Sputum")

#DESeq Analysis
diagdds<- DESeq(diagdds)

#Output the results from DESeq into a table
res <- results(diagdds)
resultsNames(diagdds)

# Reorder Results based on FDR
res = res[order(res$padj, na.last = NA), ]

#Get Taxa Names from Phyloseq Object
res = cbind(as(res, "data.frame"), as(tax_table(pruned.genus.table)[rownames(res), ], "matrix"))

#Mean relative abundance in each group
control.pruned.genus.rel.table = subset_samples(pruned.genus.rel.table, Anchor %in% c("Sputum"))
comparator.pruned.genus.rel.table = subset_samples(pruned.genus.rel.table, Anchor %in% c("URT"))
res$abundance.control <- rowMeans(data.frame(otu_table(control.pruned.genus.rel.table)))[rownames(res)]
res$abundance.comparator <- rowMeans(data.frame(otu_table(comparator.pruned.genus.rel.table)))[rownames(res)]

#Write Tables to TXT file
write.table(res,file="DESeq2 Anchors Cases (URT vs Sputum)_Genus.txt", sep="\t", col.names = NA, row.names = TRUE, quote=FALSE)

#Lollipop plot
res.sig <- res[res$padj < alpha & !is.na(res$Genus), ]
nrow(res.sig)
res.sig$abundance <- ifelse(res.sig$log2FoldChange > 0, res.sig$abundance.comparator, res.sig$abundance.control)

#Colour by direction 
res.sig$colour <- ifelse(res.sig$log2FoldChange > 0, "#F2AF88", "#858C74")
res.sig <- head(res.sig[order(-abs(res.sig$log2FoldChange)), ], 30)
res.sig <- res.sig[order(res.sig$log2FoldChange), ]
res.sig$label <- make.unique(as.character(res.sig$Genus))
res.sig$label <- factor(res.sig$label, levels = res.sig$label)

pdf("DESeq2_lollipop_URT_vs_Sputum_Cases.pdf", height = 3, width = 3)
ggplot(res.sig, aes(x = log2FoldChange, y = label)) +
  geom_segment(aes(x = 0, xend = log2FoldChange, y = label, yend = label), colour = "grey60", linewidth = 0.4) +
  geom_point(aes(size = abundance * 100), colour = res.sig$colour, alpha = 0.85) +
  geom_vline(xintercept = 0, colour = "grey40", linewidth = 0.3) +
  scale_size_continuous(range = c(1.5, 6), name = "RA (%)") +
  xlab("Log2 Fold Change") + ylab(NULL) +
  theme.pub + theme(axis.text.y = element_text(size = 6), legend.position = "bottom")
dev.off()

########## BALF (Involved vs. Uninvolved), 
#For PSB, replace "BALF" with "PSB" below and rerun

#Subset
physeq.balf=subset_samples(phyloseq, Arm  %in% c("Cases"))
physeq.balf=subset_samples(physeq.balf, Pairs  %in% c("Yes"))
physeq.balf=subset_samples(physeq.balf, Specific_Sample_Type  %in% c("Cases Involved BALF","Cases Uninvolved BALF"))
otu.table.balf = subset_taxa(physeq.balf, rowSums(otu_table(physeq.balf)) != 0)
nsamples(otu.table.balf)

#subset otu table to genus level
subset.genus.table = tax_glom(otu.table.balf, taxrank = "Genus")

#Keep taxa with more than 1 read in at least 1% of samples
filtered.genus.table = genefilter_sample(subset.genus.table, filterfun_sample(function(x) x > 1), A = 0.01 * nsamples(subset.genus.table))
pruned.genus.table = prune_taxa(filtered.genus.table, subset.genus.table)
ntaxa(pruned.genus.table)

#Add Status
sample_data(pruned.genus.table)$Status <- ifelse(grepl("Uninvolved", sample_data(pruned.genus.table)$Specific_Sample_Type), "Uninvolved", "Involved")

#Normalize data
pruned.genus.rel.table = transformSampleCounts(pruned.genus.table, normalizeSample)

#Convert Phyloseq Object to DESEq
diagdds <- phyloseq_to_deseq2(pruned.genus.table, ~ Pairs_DESeq2 + Status)

#GeoMeans
geoMeans = apply(counts(diagdds), 1, gm_mean)

# Estimate Size, Dispersion and Variance
diagdds = estimateSizeFactors(diagdds, geoMeans = geoMeans)
diagdds = estimateDispersions(diagdds)

#Choose which is the 'control' in your comparison variable
diagdds$Status <- relevel(factor(diagdds$Status), ref ="Uninvolved")

#DESeq Analysis
diagdds<- DESeq(diagdds)

#Output the results from DESeq into a table
res <- results(diagdds)
resultsNames(diagdds)

# Reorder Results based on FDR
res = res[order(res$padj, na.last = NA), ]

#Get Taxa Names from Phyloseq Object
res = cbind(as(res, "data.frame"), as(tax_table(pruned.genus.table)[rownames(res), ], "matrix"))

#Mean relative abundance in each group
control.pruned.genus.rel.table = subset_samples(pruned.genus.rel.table, Status %in% c("Uninvolved"))
comparator.pruned.genus.rel.table = subset_samples(pruned.genus.rel.table, Status %in% c("Involved"))
res$abundance.control <- rowMeans(data.frame(otu_table(control.pruned.genus.rel.table)))[rownames(res)]
res$abundance.comparator <- rowMeans(data.frame(otu_table(comparator.pruned.genus.rel.table)))[rownames(res)]

#Write Tables to TXT file
write.table(res,file="DESeq2 BALF (Involved vs Uninvolved)_Genus_Paired.txt", sep="\t", col.names = NA, row.names = TRUE, quote=FALSE)

#Lollipop plot
res.sig <- res[res$padj < alpha & !is.na(res$Genus), ]
nrow(res.sig)
res.sig$abundance <- ifelse(res.sig$log2FoldChange > 0, res.sig$abundance.comparator, res.sig$abundance.control)

#Colour by direction 
res.sig$colour <- ifelse(res.sig$log2FoldChange > 0, "#FCC052", "#5CB0FC")
res.sig <- res.sig[order(res.sig$log2FoldChange), ]
res.sig$label <- make.unique(as.character(res.sig$Genus))
res.sig$label <- factor(res.sig$label, levels = res.sig$label)

pdf("DESeq2_lollipop_paired_BALF.pdf", height = 4, width = 4)
ggplot(res.sig, aes(x = log2FoldChange, y = label)) +
  geom_segment(aes(x = 0, xend = log2FoldChange, y = label, yend = label), colour = "grey60", linewidth = 0.4) +
  geom_point(aes(size = abundance * 100), colour = res.sig$colour, alpha = 0.85) +
  geom_vline(xintercept = 0, colour = "grey40", linewidth = 0.3) +
  scale_size_continuous(range = c(1.5, 6), name = "RA (%)") +
  xlab("Log2 Fold Change") + ylab(NULL) +
  theme.pub + theme(axis.text.y = element_text(size = 6), legend.position = "bottom")
dev.off()

########## BALF (Involved vs. Controls) 
#For Uninvolved vs Controls, replace "Cases Involved BALF" with "Cases Uninvolved BALF" below and rerun

#Subset
physeq.ci=subset_samples(phyloseq, Specific_Sample_Type  %in% c("Controls BALF","Cases Involved BALF"))
otu.table.ci = subset_taxa(physeq.ci, rowSums(otu_table(physeq.ci)) != 0)
nsamples(otu.table.ci)

#subset otu table to genus level
subset.genus.table = tax_glom(otu.table.ci, taxrank = "Genus")

#Keep taxa with more than 1 read in at least 1% of samples
filtered.genus.table = genefilter_sample(subset.genus.table, filterfun_sample(function(x) x > 1), A = 0.01 * nsamples(subset.genus.table))
pruned.genus.table = prune_taxa(filtered.genus.table, subset.genus.table)
ntaxa(pruned.genus.table)

#Add Group
sample_data(pruned.genus.table)$Group <- ifelse(sample_data(pruned.genus.table)$Specific_Sample_Type == "Controls BALF", "Controls", "Involved")

#Normalize data
pruned.genus.rel.table = transformSampleCounts(pruned.genus.table, normalizeSample)

#Convert Phyloseq Object to DESEq
diagdds <- phyloseq_to_deseq2(pruned.genus.table, ~ Group)

#GeoMeans
geoMeans = apply(counts(diagdds), 1, gm_mean)

# Estimate Size, Dispersion and Variance
diagdds = estimateSizeFactors(diagdds, geoMeans = geoMeans)
diagdds = estimateDispersions(diagdds)

#Choose which is the 'control' in your comparison variable
diagdds$Group <- relevel(factor(diagdds$Group), ref ="Controls")

#DESeq Analysis
diagdds<- DESeq(diagdds)

#Output the results from DESeq into a table
res <- results(diagdds)

# Reorder Results based on FDR
res = res[order(res$padj, na.last = NA), ]

#Get Taxa Names from Phyloseq Object
res = cbind(as(res, "data.frame"), as(tax_table(pruned.genus.table)[rownames(res), ], "matrix"))

#Mean relative abundance in each group
control.pruned.genus.rel.table = subset_samples(pruned.genus.rel.table, Group %in% c("Controls"))
comparator.pruned.genus.rel.table = subset_samples(pruned.genus.rel.table, Group %in% c("Involved"))
res$abundance.control <- rowMeans(data.frame(otu_table(control.pruned.genus.rel.table)))[rownames(res)]
res$abundance.comparator <- rowMeans(data.frame(otu_table(comparator.pruned.genus.rel.table)))[rownames(res)]

#Write Tables to TXT file
write.table(res,file="DESeq2 BALF (Involved vs Controls)_Genus.txt", sep="\t", col.names = NA, row.names = TRUE, quote=FALSE)

#Lollipop plot
res.sig <- res[res$padj < alpha & !is.na(res$Genus), ]
nrow(res.sig)
res.sig$abundance <- ifelse(res.sig$log2FoldChange > 0, res.sig$abundance.comparator, res.sig$abundance.control)

#Colour by direction (positive = Involved, negative = Controls)
res.sig$colour <- ifelse(res.sig$log2FoldChange > 0, "#FCC052", "#E89DFD")
res.sig <- res.sig[order(res.sig$log2FoldChange), ]
res.sig$label <- make.unique(as.character(res.sig$Genus))
res.sig$label <- factor(res.sig$label, levels = res.sig$label)

pdf("DESeq2_lollipop_BALF_Controls_vs_Involved.pdf", height = 7, width = 5)
ggplot(res.sig, aes(x = log2FoldChange, y = label)) +
  geom_segment(aes(x = 0, xend = log2FoldChange, y = label, yend = label), colour = "grey60", linewidth = 0.4) +
  geom_point(aes(size = abundance * 100), colour = res.sig$colour, alpha = 0.85) +
  geom_vline(xintercept = 0, colour = "grey40", linewidth = 0.3) +
  scale_size_continuous(range = c(1.5, 6), name = "RA (%)") +
  xlab("Log2 Fold Change") + ylab(NULL) +
  theme.pub + theme(axis.text.y = element_text(size = 6), legend.position = "bottom")
dev.off()

