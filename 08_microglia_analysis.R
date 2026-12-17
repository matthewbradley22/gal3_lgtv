library(Seurat)
library(ggplot2)
library(UCell)
source('./langatFunctions.R')

#Load data
ParseSeuratObj_int <- LoadSeuratRds("~/Documents/ÖverbyLab/data/FilteredRpcaIntegratedDatNoDoublets.rds") 

#Colors for future plotting
umap_color_list <- c("#7047A1", "#B370AE", "#292270","#166DF0", "#6D92F8",
  "#6DC3F8","#8a0000","#F76363","#FF96A2","#D6644B","#F08C3A","#fdc087","#074F00",
  "#208d1f","#7bcd79","gray")

#Plot proportion of resident cell types over time
wt_cerebrum <- subset(ParseSeuratObj_int,
                      Treatment %in% c("PBS", "rLGTV") &
                        Organ == "Cerebrum" & 
                        Genotype == "WT"
                      )

#PBS samples
wt_cerebrum_resident_mock <- subset(wt_cerebrum,
                                    manualAnnotation %in% c(
                                      "Astrocytes",
                                      "Oligodendrocytes",
                                      "Microglia",
                                      "Endothelial",
                                      "Choroid Plexus",
                                      "Immature Neurons",
                                      "Ependymal",
                                      "Pericytes",
                                      "Muscle cells",
                                      "Neurons") & 
                                      Treatment == "PBS"
                                    )

#Infected samples
wt_cerebrum_resident_inf <- subset(wt_cerebrum,
                                   manualAnnotation %in% c(
                                     "Astrocytes",
                                     "Oligodendrocytes",
                                     "Microglia",
                                     "Endothelial",
                                     "Choroid Plexus",
                                     "Immature Neurons",
                                     "Ependymal",
                                     "Pericytes",
                                     "Muscle cells",
                                     "Neurons") & 
                                     Treatment == "rLGTV"
)

#Fig. 9A - resident cell proportions
table(wt_cerebrum_resident_mock$manualAnnotation) %>% # can include wt_cerebrum_resident_mock$Timepoint to split by time
  as.data.frame() %>%
  dplyr::mutate(freq_props = Freq / sum(Freq)) %>%
  ggplot(aes(x = "mock", y = freq_props, fill = Var1)) +
  geom_bar(
    stat = "identity",
    position = "stack",
    width = 0.4
  ) +
  scale_fill_manual(values = umap_color_list) +
  theme_classic() +
  theme(
    axis.text.x = element_text(size = 22),
    axis.text.y = element_text(size = 22),
    axis.title = element_text(size = 22),
    plot.title = element_text(size = 22)
  ) +
  xlab("") +
  ggtitle("Mock resident") +
  ylab("Proportion of cells")

table(
  wt_cerebrum_resident_inf$Timepoint,
  wt_cerebrum_resident_inf$manualAnnotation
) %>%
  as.data.frame() %>%
  dplyr::group_by(Var1) %>%
  dplyr::mutate(freq_props = Freq /
                  sum(Freq)) %>%
  ggplot(aes(x = Var1, y = freq_props, fill = Var2)) +
  geom_bar(
    stat = "identity",
    position = "stack",
    width = 0.6
  ) +
  scale_fill_manual(values = umap_color_list) +
  theme_classic() +
  theme(
    axis.text.x = element_text(size = 22),
    axis.text.y = element_text(size = 22),
    axis.title = element_text(size = 22),
    plot.title = element_text(size = 22)
  ) +
  xlab("") +
  ggtitle("Infected resident") +
  ylab("Proportion of cells")

# - - - - - - - - - - - - - 
#### Microglia analysis ####
# - - - - - - - - - - - - - 

wt_cerebrum_microglia <- subset(wt_cerebrum, manualAnnotation == "Microglia")

#Prep data for UMAP
wt_cerebrum_microglia <- prepSeuratObj(wt_cerebrum_microglia)
ElbowPlot(wt_cerebrum_microglia, ndims = 40)
wt_cerebrum_microglia <- prepUmapSeuratObj(
  wt_cerebrum_microglia,
  nDims = 15,
  reductionName = "micro.umap",
  resolution_value = 0.4
)

#Create new column for plotting by time and treatment type
wt_cerebrum_microglia$time_by_treatment <- paste(
  wt_cerebrum_microglia$Treatment,
  wt_cerebrum_microglia$Timepoint
)

#Fig. 9B - microglia UMAP by treatment and time
DimPlot(wt_cerebrum_microglia,
        reduction = "micro.umap",
        label = FALSE,
        group.by = "time_by_treatment",
        label.size = 6,
        cols = c("#D6D6D6", "#808080", "#6DC3F8", "#166DF0", "#292270")) + 
  ggtitle("Microglia") +
  theme(axis.text = element_blank(), axis.ticks = element_blank()) +
  ylab("UMAP2") +
  xlab("UMAP1")

#Seurat clusters are such that clusters 1, 2 and 4 are mock groups
#Edit to make mock clusters numbered 0, 1, and 2

wt_cerebrum_microglia$custom_clusters <- dplyr::case_when(
  wt_cerebrum_microglia$seurat_clusters == "4" ~ "0",
  wt_cerebrum_microglia$seurat_clusters == "0" ~ "4",
  .default = wt_cerebrum_microglia$seurat_clusters
)

#Fig. 9C - UMAP by cluster
DimPlot(
  wt_cerebrum_microglia,
  reduction = "micro.umap",
  label = FALSE,
  group.by = "custom_clusters",
  cols = c(
    "#6B9973",
    "#A4CE05",
    "#EDCF53",
    "#F78E93",
    "#CE3B42",
    "#8A0100"
  )
) + # used to have '#E7A515'
  ggtitle("Microglia") +
  theme(axis.text = element_blank(), axis.ticks = element_blank()) +
  ylab("UMAP2") +
  xlab("UMAP1")

#Proportion of each cluster by timepoint (only infected cells)
#Fig. 9D
microglia_infected <- subset(wt_cerebrum_microglia, Treatment == "rLGTV")

table(
  microglia_infected$Timepoint,
  microglia_infected$custom_clusters
) %>%
  as.data.frame() %>%
  dplyr::group_by(Var1) %>%
  dplyr::mutate(freq_props = Freq /
                  sum(Freq)) %>%
  ggplot(aes(x = Var1, y = freq_props, fill = Var2)) +
  geom_bar(
    stat = "identity",
    position = "stack",
    width = 0.6
  ) +
  theme_classic() +
  theme(
    axis.text.x = element_text(size = 22),
    axis.text.y = element_text(size = 22),
    axis.title = element_text(size = 22),
    plot.title = element_text(size = 22)
  ) +
  scale_fill_manual(values = c(
    "#A4CE05",
    "#EDCF53",
    "#F78E93",
    "#CE3B42",
    "#8A0100"
  )) +
  xlab("") +
  ggtitle("") +
  ylab("Proportion of cells")

# - - - - - - - - - - - - - - - - - - - - 
#### Differentially expressed genes ####
# - - - - - - - - - - - - - - - - - - - - 

#Combine all mocks into one cluster for deg analysis
wt_cerebrum_microglia$clusters_with_mock <- dplyr::case_when(
  wt_cerebrum_microglia$custom_clusters %in% c(0, 1, 2) ~ "mock",
  .default = as.character(wt_cerebrum_microglia$custom_clusters)
)

wt_cerebrum_microglia$clusters_with_mock <- factor(wt_cerebrum_microglia$clusters_with_mock, 
                                                   levels = c('mock', '3', '4', '5'))

all_clust_markers <- FindAllMarkers(
                                wt_cerebrum_microglia,
                                group.by = "clusters_with_mock",
                                test.use = "MAST",
                                only.pos = TRUE)

#Get top DEGs for each group
top_inf_clust_genes <- all_clust_markers %>%
  dplyr::group_by(cluster) %>%
  dplyr::slice_head(n = 10) %>%
  dplyr::mutate(cluster = factor(cluster, levels = c("mock", '3', '4', '5'))) %>%
  dplyr::arrange(cluster) %>%
  dplyr::pull(gene)

#Get expression levels of top DEGs
top_gene_dot_dat <- DotPlot(
  wt_cerebrum_microglia,
  features = unique(top_inf_clust_genes),
  group.by = "clusters_with_mock",
  scale = FALSE
)$data

#Custom gene order for plotting
gene_order <- c(
  "Fcrls", "Abca9","P3h2",
  "Selenop","Csmd3","St6gal1",
  "Plxna4","Vsir","Jun",
  "Hpgds", "Diaph3","Top2a",
  "Cep128","Smc2","Mki67",
  "Rad51b","Ezh2","Kif15",
  "Cit","Smc4","Ifit2",
  "Ifi204","Rnf213","Herc6",
  "Trim30a","Pik3ap1","Sp100",
  "Ddx60","Parp14", "Stat2",
  "Lilrb4a",  "Ccl5", "Gm49339",
  "Il12b", "Fmnl2","Aoah", "Il1rn",
  "Cd40","Acod1","Fth1"
)

#Fig. 9E - DEG heatmap
top_gene_dot_dat %>%
  dplyr::mutate(features.plot = factor(features.plot, levels = rev(gene_order))) %>%
  dplyr::mutate(id = factor(id, levels = c("mock", "3", "4", "5", "6"))) %>%
  ggplot(aes(x = id, y = features.plot, fill = avg.exp.scaled)) +
  geom_tile() +
  theme_classic() +
  scale_fill_gradientn(
    colours = c("#F03C0C", "#F57456", "#FFB975", "white"),
    values = c(1.0, 0.7, 0.4, 0)
  ) +
  ylab("") +
  xlab("cluster") +
  theme(axis.text = element_text(size = 16))

# - - - - - - - - - - - - - - - - 
#### Pathway analysis (ORA) ####
# - - - - - - - - - - - - - - - - 

#Get degs of each infected group vs mock
infected_clust_markers <- lapply(levels(wt_cerebrum_microglia$clusters_with_mock)[2:4], 
                            FUN = function(x){
                              print(paste("starting", x))
                              
                              #Find markers of each infected cluster vs each mock cluster
                              cur_markers <- FindMarkers(
                                wt_cerebrum_microglia,
                                group.by = "clusters_with_mock",
                                ident.1 = x, 
                                ident.2 = 'mock',
                                test.use = "MAST",
                                only.pos = TRUE)
                              
                              #Label clusters
                              cur_markers$cluster = paste('cluster', x, sep = ' ')
                              
                              #Add gene column
                              cur_markers_w_gene <- cur_markers  %>% 
                                rownames_to_column(var = 'gene') 
                              
                              cur_markers_w_gene
                            })

names(infected_clust_markers) = paste0('cluster', 3:5)

infected_clust_markers_df <- do.call(rbind, infected_clust_markers)

#Look at pathways upregulated in each infected cluster

infected_cluster_paths <- lapply(unique(infected_clust_markers_df$cluster), FUN = function(x){
    cur_genes <- dplyr::filter(infected_clust_markers_df, 
                               cluster == x &
                                 p_val_adj < 0.01 &
                                 avg_log2FC > 1)
    
    cur_paths = gprofiler2::gost(cur_genes$gene,
      organism = "mmusculus",
      evcodes = TRUE,
      sources = c("GO:BP", "KEGG", "GO:CC", "GO:MP")
    )
    
    return(cur_paths)
})

names(infected_cluster_paths) <- unique(infected_clust_markers_df$cluster)

#Get same pathways in each comparison to plot together and compare
paths_to_plot <- lapply(
  names(infected_cluster_paths),
  FUN = function(x) {
    cur_dat <- infected_cluster_paths[[x]]$result
    relevant_paths <- cur_dat[cur_dat$term_name %in% c(
      "response to stress",
      "innate immune response",
      "cell cycle process",
      "chromosome segregation",
      "immune system process",
      "defense response"
    ), ]
    paths_to_return <- relevant_paths[, c("term_name", "p_value")]
    paths_to_return$id = x
    paths_to_return
  }
)

#Fig. 9F bar plot
do.call(rbind, paths_to_plot) %>%
  add_row(id = "cluster 4", 
          term_name = "chromosome segregation",
          p_value = 1) %>%
  add_row(id = "cluster 5",
          term_name = "chromosome segregation",
          p_value = 1) %>%
  dplyr::mutate(id = factor(id, levels = rev(c(
    paste0("cluster ", 3:5))))) %>%
  ggplot(aes(x = -log10(p_value), y = term_name, fill = id)) +
  geom_bar(stat = "identity", position = "dodge", color = "black") +
  theme_classic() +
  scale_fill_manual(values = c("#8A0100", "#CE3B42", "#F78E93")) +
  theme(axis.text = element_text(size = 16)) +
  guides(fill = guide_legend(reverse = TRUE)) +
  ylab("")

# - - - - - - - - - - - - - - - - - - 
#### F480 expression over time ####
# - - - - - - - - - - - - - - - - - - 

#Look at f480 changes over time in microglia
#Fig. 9G
DotPlot(
  wt_cerebrum_microglia,
  features = "Adgre1",
  group.by = "custom_clusters",
  scale = FALSE
)$data %>%
  dplyr::mutate(id = factor(id, levels = c("0", "1", "2", "3", "4", "5"))) %>%
  ggplot(aes(
    x = id,
    y = features.plot,
    fill = avg.exp.scaled,
    size = pct.exp
  )) +
  geom_point(pch = 21) +
  theme_classic() +
  scale_fill_gradientn(
    colours = c("white", "#FFD991", "#FF7530", "#FF4024"),
    values = c(0, 0.3, 0.6, 1), limits = c(0,1.3)
  ) +
  ggtitle("F4/80")

# - - - - - - - - - - - - - - - - - 
#### Microglia gene set scores ####
# - - - - - - - - - - - - - - - - - 

#Gene sets from https://www.nature.com/articles/s41590-026-02472-z

#Phagocytosis
phagocytosis <- c("Apoe", "Axl", "C3ar1", "Cd9",
                  "Cd63", "Cd68", "Lgals3", "Myo1e", "Spp1",
                  "Trem2", "Tyrobp")

#Assign each cell a phagocytosis score
wt_cerebrum_microglia <- AddModuleScore_UCell(
  wt_cerebrum_microglia, 
  features = list("phagocytosis" = phagocytosis),
  maxRank = 1200,
  name = NULL)

#Get phagocytosis data from each cluster
phago_vln_dat <- VlnPlot(
  object = wt_cerebrum_microglia,
  features = "phagocytosis",
  group.by = "custom_clusters",
  pt.size = 0
)$data

#Fig. 9H - Phagocytosis violin plot
ggplot(phago_vln_dat, aes(x = ident, y = phagocytosis)) +
  geom_violin(aes(fill = ident), scale = "width") +
  geom_boxplot(
    width = 0.2,
    color = "black",
    alpha = 0,
    outlier.shape = NA
  ) +
  theme_classic() +
  ggtitle("phagocytosis") +
  theme(plot.title = element_text(size = 15, face = "bold")) +
  scale_fill_manual(values = c(
    "#6B9973",
    "#A4CE05",
    "#EDCF53",
    "#F78E93",
    "#CE3B42",
    "#8A0100"
  )) +
  # ylim(-0.01, 0.6)+
  xlab("") +
  ylab("")

#Inflammation associated gene list from 
#https://link.springer.com/article/10.15252/embr.201846171#Sec2 
# supplemental dataset 1

#441 genes long
IAM_gene_list <- read.csv("~/Documents/ÖverbyLab/data/gal3/IAM_gene_list.csv", header=FALSE)
IAM_genes <- IAM_gene_list$V1

#Give each cell an inflammatory associated score
wt_cerebrum_microglia <- AddModuleScore_UCell(
  wt_cerebrum_microglia,
  features = list("inflammatory_score" = IAM_genes),
  maxRank = 1200,
  name = NULL
)

#Get inflammatory score data from each cluster
iam_vln_dot <- VlnPlot(
  object = wt_cerebrum_microglia,
  features = "inflammatory_score",
  group.by = "custom_clusters",
  pt.size = 0
)$data

#Fig. 9I - IAM score violin plot
ggplot(iam_vln_dot, aes(x = ident, y = inflammatory_score)) +
  geom_violin(aes(fill = ident), scale = "width") +
  geom_boxplot(
    width = 0.2,
    color = "black",
    alpha = 0,
    outlier.shape = NA
  ) +
  theme_classic() +
  ggtitle("inflammatory score") +
  theme(plot.title = element_text(size = 15, face = "bold")) +
  scale_fill_manual(values = c(
    "#6B9973",
    "#A4CE05",
    "#EDCF53",
    "#F78E93",
    "#CE3B42",
    "#8A0100"
  )) +
  ylim(-0.01, 0.3) +
  xlab("") +
  ylab("")

#Virus associated gene list from 
#https://link.springer.com/article/10.1186/s12974-025-03471-x#Sec27
# Import gene lists from supplemental table 3 (last excel sheet in supp)

subcluster_gene_list <- read.csv("~/Documents/ÖverbyLab/scPlots/galectin3_proj/microglia/vam_gene_list.csv")
vam_genes <- subcluster_gene_list[subcluster_gene_list$celltype == "Microglia" &
                                    subcluster_gene_list$cluster == 14, ]$gene

#Violin plot using all genes (should be 464 genes)
wt_cerebrum_microglia <- AddModuleScore_UCell(
  wt_cerebrum_microglia,
  features = list("vam" = vam_genes),
  maxRank = 1200,
  name = NULL
)

vam_vln_dat <- VlnPlot(
  object = wt_cerebrum_microglia,
  features = 'vam',
  group.by = "custom_clusters",
  pt.size = 0
)$data

#Fig. 9J - VAM violin plot
ggplot(vam_vln_dat, aes(x = ident, y = vam)) +
  geom_violin(aes(fill = ident), scale = "width") +
  geom_boxplot(
    width = 0.2,
    color = "black",
    alpha = 0,
    outlier.shape = NA
  ) +
  theme_classic() +
  ggtitle("VAM") +
  theme(plot.title = element_text(size = 15, face = "bold")) +
  scale_fill_manual(values = c(
    "#6B9973",
    "#A4CE05",
    "#EDCF53",
    "#F78E93",
    "#CE3B42",
    "#8A0100"
  )) +
  ylim(-0.01, 0.45) +
  xlab("") +
  ylab("")

#Cytokine production score
cyto_production <- c("Ccl2", "Cxcl10", "Il10", "Il1b", "Nfkbia", "Tnf")

wt_cerebrum_microglia <- AddModuleScore_UCell(wt_cerebrum_microglia,
                                              features = list("cytokine_production" = cyto_production),
                                              maxRank = 1200,
                                              name = NULL)

cyto_vln_dat <- VlnPlot(
  object = wt_cerebrum_microglia,
  features = "cytokine_production",
  group.by = "custom_clusters",
  pt.size = 0
)$data

#Fig. 9K - cytokine production violin plot
ggplot(cyto_vln_dat, aes(x = ident, y = cytokine_production)) +
  geom_violin(aes(fill = ident), scale = "width") +
  #geom_boxplot(width=0.2, color="black", alpha = 0, outlier.shape = NA)+
  theme_classic() +
  ggtitle("cytokine production") +
  theme(plot.title = element_text(size = 15, face = "bold")) +
  scale_fill_manual(values = c(
    "#6B9973",
    "#A4CE05",
    "#EDCF53",
    "#F78E93",
    "#CE3B42",
    "#8A0100"
  )) +
  ylim(-0.01, 0.95) +
  xlab("") +
  ylab("") 

#Antigen presentation score
antigen_pres <- c("B2m", "H2-D1", "H2-Aa",
  "H2-Ab1", "H2-DMa", "H2-Eb1",
  "H2-K1", "Nlrc5")

wt_cerebrum_microglia <- AddModuleScore_UCell(
  wt_cerebrum_microglia,
  features = list("antigen_presentation" = antigen_pres),
  maxRank = 1200,
  name = NULL
)

antigen_pres_dat <- VlnPlot(
  object = wt_cerebrum_microglia,
  features = "antigen_presentation",
  group.by = "custom_clusters",
  pt.size = 0
)$data

#Fig. 9L - antigen presentation violin plot
ggplot(antigen_pres_dat, aes(x = ident, y = antigen_presentation)) +
  geom_violin(aes(fill = ident), scale = "width") +
  geom_boxplot(
    width = 0.2,
    color = "black",
    alpha = 0,
    outlier.shape = NA
  ) +
  theme_classic() +
  ggtitle("antigen presentation") +
  theme(plot.title = element_text(size = 15, face = "bold")) +
  scale_fill_manual(values = c(
    "#6B9973",
    "#A4CE05",
    "#EDCF53",
    "#F78E93",
    "#CE3B42",
    "#8A0100"
  )) +
  ylim(-0.01, 0.6) +
  xlab("") +
  ylab("")

#Proliferation scores
proliferation <- c("Birc5", "Brip1", "Mcm5", "Mki67", "Rad51b", "Top2a")

wt_cerebrum_microglia <- AddModuleScore_UCell(
  wt_cerebrum_microglia,
  features = list("proliferation" = proliferation),
  maxRank = 1200,
  name = NULL
)

prolif_dat <- VlnPlot(
  object = wt_cerebrum_microglia,
  features = "proliferation",
  group.by = "custom_clusters",
  pt.size = 0
)$data

#Fig. 9M - proliferation score violin plots
ggplot(prolif_dat, aes(x = ident, y = proliferation)) +
  geom_violin(aes(fill = ident), scale = "width") +
  geom_boxplot(
    width = 0.2,
    color = "black",
    alpha = 0,
    outlier.shape = NA
  ) +
  theme_classic() +
  ggtitle("proliferation") +
  theme(plot.title = element_text(size = 15, face = "bold")) +
  scale_fill_manual(values = c(
    "#6B9973",
    "#A4CE05",
    "#EDCF53",
    "#F78E93",
    "#CE3B42",
    "#8A0100"
  )) +
  ylim(-0.01, 0.95) +
  xlab("") +
  ylab("")

# - - - - - - - - - - - - - - - - - - 
#### Analysis of mock microglia ####
# - - - - - - - - - - - - - - - - - - 

microglia_mock <- subset(wt_cerebrum_microglia, Treatment == "PBS")

#Proportion of mock cells in each cluster by timepoint
#Fig. S7 A
table(microglia_mock$Timepoint, microglia_mock$custom_clusters) %>%
  as.data.frame() %>%
  dplyr::group_by(Var1) %>%
  dplyr::mutate(freq_props = Freq /
                  sum(Freq)) %>%
  ggplot(aes(x = Var1, y = freq_props, fill = Var2)) +
  geom_bar(
    stat = "identity",
    position = "stack",
    width = 0.6
  ) +
  theme_classic() +
  theme(
    axis.text.x = element_text(size = 22),
    axis.text.y = element_text(size = 22),
    axis.title = element_text(size = 22),
    plot.title = element_text(size = 22)
  ) +
  scale_fill_manual(values = c(
    "#A4CE05",
    "#E7A515",
    "#EDCF53",
    "#F78E93",
    "#CE3B42",
    "#8A0100"
  )) +
  xlab("") +
  ggtitle("") +
  ylab("Proportion of cells")

#Pathways upergulated in each mock pathway compared to all other pathways
all_clust_markers <- FindAllMarkers(
  wt_cerebrum_microglia,
  group.by = "custom_clusters",
  test.use = "MAST",
  only.pos = TRUE
)

all_clust_markers_sig <- dplyr::filter(all_clust_markers, p_val_adj < 0.01 &
                                    avg_log2FC > 1)

# Get upregulated pathways in all clusters
all_clust_path_list <- list()

#Set url for gprofiler2 for reproducibility
gprofiler2::set_base_url('https://biit.cs.ut.ee/gprofiler/')

for (i in 1:length(unique(all_clust_markers_sig$cluster))) {
  print(paste("cluster", unique(all_clust_markers_sig$cluster)[i]))
  cur_cluster <- all_clust_markers_sig[all_clust_markers_sig$cluster == unique(all_clust_markers_sig$cluster)[i], ]
  cur_cluster_paths <- gprofiler2::gost(
    query = rownames(cur_cluster),
    organism = "mmusculus",
    evcodes = TRUE,
    sources = c("GO:BP", "KEGG", "GO:CC", "GO:MP")
  )
  all_clust_path_list[[length(all_clust_path_list) + 1]] <- cur_cluster_paths$result
}

names(all_clust_path_list) <- paste("cluster", unique(all_clust_markers_sig$cluster), sep = "_")

# Look at mock clusters
clust0_paths <- all_clust_path_list$cluster_0[c("p_value", "term_name")] %>% dplyr::mutate(cluster = "0")
clust1_paths <- all_clust_path_list$cluster_1[c("p_value", "term_name")] %>% dplyr::mutate(cluster = "1")
clust2_paths <- all_clust_path_list$cluster_2[c("p_value", "term_name")] %>% dplyr::mutate(cluster = "2")

mock_cluster_paths <- rbind(clust0_paths, clust1_paths, clust2_paths)
mock_cluster_paths$term_name <- factor(mock_cluster_paths$term_name, levels = rev(unique(mock_cluster_paths$term_name)))

#Fig. S7B - Barplot of upregulated pathways in mock clusters
mock_cluster_paths %>%
  dplyr::group_by(cluster) %>%
  dplyr::slice_head(n = 7) %>%
  mutate(
    reord = as.numeric(p_value) + as.numeric(cluster),
    term_name = fct_reorder(term_name, reord, .desc = F)
  ) %>%
  ggplot(aes(
    x = -log10(p_value),
    y = reorder(term_name, (reord)),
    fill = cluster
  )) +
  geom_col(position = "dodge") +
  theme_classic() +
  scale_fill_manual(values = c("#6B9973", "#A4CE05", "#EDCF53")) +
  ylab("") +
  geom_vline(xintercept = -log10(0.05), linetype = "dashed")

# - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
#### Supplementary dotplots / violin plots of gene sets ####
# - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 

#Quick look at Tgfb1, a homeostasis marker in microglia
#Fig. S7 C
FeaturePlot(wt_cerebrum_microglia, features = 'Tgfb1', reduction = "micro.umap")

#homeostasis violin and dot plots
wt_cerebrum_microglia <- AddModuleScore_UCell(
  wt_cerebrum_microglia,
  features = list("homeostasis" = c(
    "Olfml3", "Fcrls", "Tmem119", "Gpr34", "Mef2c"
  )),
  maxRank = 1200,
  name = NULL
)

homestasis_dat <- VlnPlot(
  object = wt_cerebrum_microglia,
  features = "homeostasis",
  group.by = "custom_clusters",
  pt.size = 0
)$data

#Fig. S7 D - homeostasis violin plot
ggplot(homestasis_dat, aes(x = ident, y = homeostasis)) +
  geom_violin(aes(fill = ident), scale = "width") +
  geom_boxplot(
    width = 0.2,
    color = "black",
    alpha = 0,
    outlier.shape = NA
  ) +
  theme_classic() +
  ggtitle("homeostasis") +
  theme(plot.title = element_text(size = 15, face = "bold")) +
  scale_fill_manual(values = c(
    "#6B9973",
    "#A4CE05",
    "#EDCF53",
    "#F78E93",
    "#CE3B42",
    "#8A0100"
  )) +
  ylim(-0.01, 0.95) +
  xlab("") +
  ylab("")

#Dotplot of homeostasis genes
homeo_markers <- DotPlot(
  wt_cerebrum_microglia,
  features = c("Olfml3", "Fcrls", "Tmem119", "Gpr34", "Mef2c"),
  group.by = "seurat_clusters",
  scale = FALSE
)$data

#Fig. S7 E
ggplot(homeo_markers, aes(x = id,y = features.plot,
    fill = avg.exp.scaled, size = pct.exp)) +
  geom_point(pch = 21) +
  theme_classic() +
  scale_fill_gradientn(
    colours = c("white", "#FFD991", "#FF7530", "#FF4024"),
    values = c(0, 0.3, 0.6, 1)) +
  ggtitle("Homeostatic genes")

#surveillance violin and dot plots

surveillance <- c("Hexb", "Olfml3", "P2ry12",
  "Siglech", "Sparc", "Tgfbr1", "Tmem119")

wt_cerebrum_microglia <- AddModuleScore_UCell(
  wt_cerebrum_microglia,
  features = list("surveillance" = surveillance),
  maxRank = 1200,
  name = NULL
)

surv_vln_dat <- VlnPlot(
  object = wt_cerebrum_microglia,
  features = "surveillance",
  group.by = "custom_clusters",
  pt.size = 0
)$data

#Fig. S7 F - violon plot of surveillance gene set
ggplot(surv_vln_dat, aes(x = ident, y = surveillance)) +
  geom_violin(aes(fill = ident), scale = "width") +
  geom_boxplot(
    width = 0.2,
    color = "black",
    alpha = 0,
    outlier.shape = NA
  ) +
  theme_classic() +
  ggtitle("surveillance") +
  theme(plot.title = element_text(size = 15, face = "bold")) +
  scale_fill_manual(values = c(
    "#6B9973",
    "#A4CE05",
    "#EDCF53",
    "#F78E93",
    "#CE3B42",
    "#8A0100"
  )) +
  ylim(-0.01, 0.95) +
  xlab("") +
  ylab("")

#Fig. S7 G - dot plots of surveillance gene set
DotPlot(
  wt_cerebrum_microglia,
  features = surveillance,
  group.by = "custom_clusters",
  scale = FALSE
)$data %>%
  ggplot(aes(
    x = id,
    y = features.plot,
    size = pct.exp,
    fill = avg.exp.scaled
  )) +
  geom_point(pch = 21) +
  theme_classic() +
  scale_fill_gradientn(
    colours = c("white", "#FFD991", "#FF7530", "#FF4024"),
    values = c(0, 0.3, 0.6, 1)
  ) +
  ggtitle("Surveillance genes")

#Fig. S7 H - phagocytosis dot plot
DotPlot(
  wt_cerebrum_microglia,
  features = phagocytosis,
  group.by = "custom_clusters",
  scale = FALSE
)$data %>%
  ggplot(aes(
    x = id,
    y = features.plot,
    size = pct.exp,
    fill = avg.exp.scaled
  )) +
  geom_point(pch = 21) +
  theme_classic() +
  scale_fill_gradientn(
    colours = c("white", "#FFD991", "#FF7530", "#FF4024"),
    values = c(0, 0.3, 0.6, 1)
  ) +
  ggtitle("phagocytosis genes")

#Fig S7 I - IAM dotplot
# LPS inflammatory markers
lps_markers <- c("Ms4a6c",  "Msr1", "Igsf6", "Ms4a6b",
                 "Ms4a6d", "Srgn", "Ccl12", "Slfn2",
                 "D17H6S56E-5","Gpr84","Saa3","Ctsc",
                 "Pilra", "Ifi204", "Nfkbia","mt-Rnr1",
                 "Ifitm3","Rps2", "AW112010","C3ar1",
                 "Cpd","Cd52")

lps_dot <- DotPlot(
  wt_cerebrum_microglia,
  features = lps_markers,
  group.by = "custom_clusters",
  scale = FALSE
)$data

ggplot(
  lps_dot,
  aes(
    x = id,
    y = features.plot,
    fill = avg.exp.scaled,
    size = pct.exp
  )
) +
  geom_point(pch = 21) +
  theme_classic() +
  scale_fill_gradientn(
    colours = c("white", "#FFD991", "#FF7530", "#FF4024"),
    values = c(0, 0.3, 0.6, 1)
  ) +
  ggtitle("IAM (inflammatory markers)")

#Fig. S7 J - vam gene dotplot
top_vam_genes <- head(vam_genes, n = 12)

vam_dot <- DotPlot(
  wt_cerebrum_microglia,
  features = top_vam_genes,
  group.by = "custom_clusters",
  scale = FALSE
)$data

ggplot(
  vam_dot,
  aes(
    x = id,
    y = features.plot,
    fill = avg.exp.scaled,
    size = pct.exp
  )
) +
  geom_point(pch = 21) +
  theme_classic() +
  scale_fill_gradientn(
    colours = c("white", "#FFD991", "#FF7530", "#FF4024"),
    values = c(0, 0.3, 0.6, 1)
  ) +
  ggtitle("VAM Markers")

#Fig. S7 K - cytokine production dotplot
DotPlot(
  wt_cerebrum_microglia,
  features = cyto_production,
  group.by = "custom_clusters",
  scale = FALSE
)$data %>%
  ggplot(aes(
    x = id,
    y = features.plot,
    size = pct.exp,
    fill = avg.exp.scaled
  )) +
  geom_point(pch = 21) +
  theme_classic() +
  scale_fill_gradientn(
    colours = c("white", "#FFD991", "#FF7530", "#FF4024"),
    values = c(0, 0.3, 0.6, 1)
  ) +
  ggtitle("cytokine production genes")

#Fig. S7 L - antigen presentation
DotPlot(
  wt_cerebrum_microglia,
  features = antigen_pres,
  group.by = "custom_clusters",
  scale = FALSE
)$data %>%
  ggplot(aes(
    x = id,
    y = features.plot,
    size = pct.exp,
    fill = avg.exp.scaled
  )) +
  geom_point(pch = 21) +
  theme_classic() +
  scale_fill_gradientn(
    colours = c("white", "#FFD991", "#FF7530", "#FF4024"),
    values = c(0, 0.3, 0.6, 1)
  ) +
  ggtitle("Antigen presentation genes")

#Fig. S7 M - proliferation gene dot plot
DotPlot(
  wt_cerebrum_microglia,
  features = proliferation,
  group.by = "custom_clusters",
  scale = FALSE
)$data %>%
  ggplot(aes(
    x = id,
    y = features.plot,
    size = pct.exp,
    fill = avg.exp.scaled
  )) +
  geom_point(pch = 21) +
  theme_classic() +
  scale_fill_gradientn(
    colours = c("white", "#FFD991", "#FF7530", "#FF4024"),
    values = c(0, 0.3, 0.6, 1)
  ) +
  ggtitle("Proliferation genes")



