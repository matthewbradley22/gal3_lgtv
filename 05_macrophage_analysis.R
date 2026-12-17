library(Seurat)
library(tibble)
library(UCell)
library(ggplot2)
library(rstatix)
library(gprofiler2)
library(celldex)
library(SingleR)
library(monocle3)
library(SeuratWrappers)
source('./langatFunctions.R')

#Load data
ParseSeuratObj_int <- LoadSeuratRds("~/Documents/ÖverbyLab/data/FilteredRpcaIntegratedDatNoDoublets.rds") 

#Subset to monocytes/macrophages in infected samples
macrophages_wt_infected <- subset(ParseSeuratObj_int, Treatment == 'rLGTV'& Organ == 'Cerebrum' & 
                                    Genotype == 'WT' & manualAnnotation == 'Macrophage/Monocytes')  

#Prepare umap for infected samples
macrophages_wt_infected <- prepSeuratObj(macrophages_wt_infected)
ElbowPlot(macrophages_wt_infected, ndims = 40)
macrophages_wt_infected <- prepUmapSeuratObj(macrophages_wt_infected, nDims = 20, reductionName = 'wt.infected.mac.umap',
                                             resolution_value = 0.8)

#Load colors for future plots
newCols <-  c(brewer.pal(12, 'Paired'), '#99FFE6', '#CE99FF', '#18662E','#737272',  '#FF8AEF')

#Fig 7A
DimPlot(macrophages_wt_infected, reduction = 'wt.infected.mac.umap', label = FALSE, group.by = 'Timepoint',
        label.size = 8)+
  ggtitle('WT Cerebrum Macrophages')+
  xlab('UMAP 1')+
  ylab('UMAP 2')+
  theme(legend.text=element_text(size=16),
        plot.title = element_text(size = 22))+
  guides(colour = guide_legend(override.aes = list(size=8)))+
  scale_colour_manual(values = c("#292270","#166DF0", "#6DC3F8"))

#Proportions of monocyte/macrophages at each timepoint
#Fig 7B
macrophages_wt_infected[[]] %>% dplyr::group_by(Timepoint) %>% 
  dplyr::summarise(count = n()) %>% 
  dplyr::mutate(prop = count / sum(count)) %>% 
  ggplot(aes(y = prop, x = '', fill = Timepoint))+
  geom_bar(position = 'stack', stat = 'identity')+
  theme_classic()+
  scale_fill_manual(values = c("#292270","#166DF0", "#6DC3F8"))


# - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
#### Differentially expressed genes between early and late timepoints ####
# - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 


#Examine what separates day 5 from other timepoints
macrophages_wt_infected$time_collapsed <- ifelse(macrophages_wt_infected$Timepoint == 'Day 5', yes = 'Day 5',no = 'Day 3/4')

macro_markers <- FindMarkers(macrophages_wt_infected, group.by = 'time_collapsed', test.use = 'MAST',
                                  ident.1 = 'Day 5')

#Volcano plot of markers.
#Fig 7C
macro_markers %>% dplyr::mutate(direction = case_when(p_val_adj < 0.01 & (avg_log2FC) > 1 ~ 'Day 5',
                                                           p_val_adj < 0.01 & (avg_log2FC) < -1 ~ 'Day 3/4',
                                                           .default = 'not_sig')) %>%
  ggplot(aes(x = avg_log2FC, y = -log10(p_val_adj), color = direction))+
  geom_point(alpha = 1)+
  scale_color_manual(values = c("#166DF0", "#6DC3F8", 'lightgrey'))+
  theme_classic()+
  geom_hline(yintercept = -log10(0.01))+
  geom_vline(xintercept = -1)+
  geom_vline(xintercept = 1)

sum(macro_markers$avg_log2FC > 1 & macro_markers$p_val_adj < 0.01)
sum(macro_markers$avg_log2FC < -1 & macro_markers$p_val_adj < 0.01)

#Plot top up and top down regulated genes
top_up <- dplyr::filter(macro_markers, avg_log2FC > 1 & p_val_adj < 0.01) %>% head(n = 10)
top_down <- dplyr::filter(macro_markers, avg_log2FC < -1 & p_val_adj < 0.01) %>% head(n = 10)

deg_dotplot_dat <- DotPlot(macrophages_wt_infected, features = c(rownames(top_up), 
                           rownames(top_down)), 
                           group.by = 'Timepoint', scale = FALSE)$data

#Fig 7D
ggplot(deg_dotplot_dat, aes(x = features.plot, y = id))+
  geom_point(aes(fill = avg.exp.scaled, size = pct.exp), pch=21)+
  theme(axis.text.x = element_text(angle = 90, size = 16),
        axis.text.y = element_text(size = 16),
        panel.background = element_blank(),
        axis.line = element_line(colour = "black"))+
  scale_size(range = c(0.01, 12), name = 'Percent expressed') +
  scale_fill_gradientn(colours = c('white', '#FFD991', '#FF7530', '#FF4024'), 
                       values = c(0, 0.3, 0.6, 1),
                       name = 'Average Expression')+
  ylab('')+
  xlab('')


# - - - - - - - - - - - - - - - - - - - - - - 
#### Monocyte/Macrophage identity scores ####
# - - - - - - - - - - - - - - - - - - - - - - 

#Macrophage gene sets from Fig. 2 https://link.springer.com/article/10.1186/s12974-016-0581-z

macrophage_subset_markers <- list(M1_signature = c('Tnf', 'Il1b', 'Il6', 'Il12a', 'Il23a', 'Il27', 'Nos2', 'Ido1', 'Irf5',
                                                   'Socs1', 'Marco', 'Cd80', 'Cd86', 'Cd274', 'C1d', 'C1qa', 'C1qb', 'C1qbp', 'C1qc',
                                                   'C1qtnf1', 'C3', 'C3ar1', 'C5ar1', 'Itgb2', 'Ccl2', 'Ccl3', 'Ccl4', 'Ccl5', 'Cxcl9',
                                                   'Cxcl10', 'Cxcl16', 'Ccr7'),
                                  Il4_alt_signature = c('Arg1', 'Mrc1', 'Chil3', 'Tgm2', 'Il1rn', 'Msr1', 'Pdcd1lg2', 'Cd209a', 'Clec10a', 'Retnla', 'Alox15',
                                                        'Socs2', 'Irf4', 'Ppard', 'Pparg', 'Ccl17', 'Ccl24'),
                                  Il10_M2c_signature = c('Il10', 'Il4ra', 'Tgfb1', 'Nfil3', 'Sbno2', 'Socs3', 'Fcgr1', 'Fcgr2b', 'Fcgr3', 'Marco',
                                                         'Cxcl13'),
                                  mhc2_sig = c('H2-Aa', 'H2-Ab1', 'H2-DMa', 'H2-DMb1', 'H2-DMb2', 'H2-Eb1'))

#Use UCell to calculate cell scores for gene signatures

#Calculate median gene count for maxRank parameter per the UCell docs
median_genes <- round(median(macrophages_wt_infected$nFeature_RNA))

#Macrophage scores
macrophages_wt_infected <- AddModuleScore_UCell(macrophages_wt_infected, features = macrophage_subset_markers, maxRank=median_genes)

#M1 sgnature. Fig 7E
VlnPlot(macrophages_wt_infected, features = 'M1_signature_UCell', group.by = 'Timepoint', pt.size = 0, cols = c("#292270","#166DF0", "#6DC3F8"))+
  theme(legend.position = 'none')+
  ggtitle('Classical Activation Score')+
  geom_boxplot(width = 0.1, position = position_dodge(0.9), alpha = 0.5,
               fill = 'white')+
  ylim(c(-0.01, 0.4))+
  xlab('')

#Statistical comparison
kruskal.test(M1_signature_UCell ~ Timepoint, data = macrophages_wt_infected[[]])
dunn_test(macrophages_wt_infected[[]], M1_signature_UCell ~ Timepoint, p.adjust.method = "holm", detailed = TRUE)

#Alternative activation scores. Fig 7F
VlnPlot(macrophages_wt_infected, features = 'Il4_alt_signature_UCell', group.by = 'Timepoint', pt.size = 0, cols = c("#292270","#166DF0", "#6DC3F8"))+
  theme(legend.position = 'none')+
  geom_boxplot(width = 0.1, position = position_dodge(0.9), alpha = 0.5,
               fill = 'white')+
  ylim(c(-0.01, 0.4))+
  ggtitle('Alternate Activation Score')

#Statistical comparison
kruskal.test(Il4_alt_signature_UCell ~ Timepoint, data = macrophages_wt_infected[[]])
dunn_test(macrophages_wt_infected[[]], Il4_alt_signature_UCell ~ Timepoint, p.adjust.method = "holm", detailed = FALSE)

#M2c score. #Fig 7G
VlnPlot(macrophages_wt_infected, features = 'Il10_M2c_signature_UCell', group.by = 'Timepoint', pt.size = 0,  cols = c("#292270","#166DF0", "#6DC3F8"))+
  theme(legend.position = 'none')+
  geom_boxplot(width = 0.1, position = position_dodge(0.9), alpha = 0.5,
               fill = 'white')+
  ylim(c(-0.01, 0.4))+
  ggtitle('M2c Score')

#Statistical comparison
kruskal.test(Il10_M2c_signature_UCell ~ Timepoint, data = macrophages_wt_infected[[]])
dunn_test(macrophages_wt_infected[[]], Il10_M2c_signature_UCell ~ Timepoint, p.adjust.method = "holm", detailed = FALSE)

#Compare slopes of M1 and M2 signatures
#Fig 7H
ggplot(macrophages_wt_infected[[]], aes (x = M1_signature_UCell, y = Il4_alt_signature_UCell))+
  geom_point(alpha = 0.8, aes(color = Timepoint))+
  geom_smooth(method = 'lm', se = FALSE, color = 'black')+
  theme_classic() +
  xlab('M1 Signature')+
  ylab('M2 Signature')+
  ylim(c(0,0.38))+
  scale_colour_manual(values =c("#292270","#166DF0", "#6DC3F8"))

# - - - - - - - - - - - - - - - - - - - - - 
#### Pathway Enrichment Analysis (ORA) ####
# - - - - - - - - - - - - - - - - - - - - - 

#Set gprofiler database version for consistent results 
gprofiler2::set_base_url('https://biit.cs.ut.ee/gprofiler_archive3/e113_eg59_p19/')

#Genes upregulated at day 5
day5_up_markers <- dplyr::filter(macro_markers, (avg_log2FC) > 1 & p_val_adj < 0.01)

#Genes downregulated at day 5
day5_down_markers <- dplyr::filter(macro_markers, (avg_log2FC) < -1 & p_val_adj < 0.01)

#Run pathway enrichment analyses by timepoint
#Upregulated pathways at day 5
day5_paths <- gprofiler2::gost(query = rownames(day5_up_markers), organism = 'mmusculus', evcodes = TRUE, 
                               sources = c('GO:BP', 'GO:CC', 'GO:MF', 'KEGG'))
day5_up_paths <- day5_paths$result[c('p_value', 'term_size', 'intersection_size', 'source', 'term_name')]
day5_up_paths$cluster = 'Day 5'

#Downregulated pathways at day 5
day_5_down_paths <- gprofiler2::gost(query = rownames(day5_down_markers), organism = 'mmusculus', 
                                     evcodes = TRUE, sources = c('GO:BP', 'GO:CC', 'GO:MF', 'KEGG'))
day_5_down_paths <- day_5_down_paths$result[c('p_value', 'term_size', 'intersection_size', 'source', 'term_name')]
day_5_down_paths$cluster = 'Day 3/4'

#Pathway visualizations

#Day 5 down GO:BP (Fig S6A)
day_5_down_paths_head <- day_5_down_paths %>% 
  dplyr::arrange(p_value) %>% dplyr::filter(source %in% c('GO:BP')) %>% head(n = 10)
day_5_down_paths_head$term_name = factor(day_5_down_paths_head$term_name, levels = rev(day_5_down_paths_head$term_name))

ggplot(day_5_down_paths_head, aes(x = -log10(p_value), y = term_name, fill = -log10(p_value)))+
  geom_bar(stat = 'identity', width = 0.5, color = 'black')+
  theme(axis.line = element_line(colour = "black"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_blank(),
        panel.background = element_blank(),
        axis.text.y = element_text(size = 11),
        plot.title = element_text(hjust = 0, size = 18))+
  guides(fill="none")+
  #geom_vline(xintercept = -log10(0.01), color = 'orange', linetype = 'dashed', linewidth = 1.1)+
  ylab('')+
  xlab('-log10 p-value')+
  ggtitle('Day 3/4 paths')

#Day 5 down KEGG (Fig. S6C)
day_5_down_paths_head_kegg <- day_5_down_paths %>% dplyr::arrange(p_value) %>% dplyr::filter(source == 'KEGG') %>% head(n = 10)
day_5_down_paths_head_kegg$term_name = factor(day_5_down_paths_head_kegg$term_name, levels = rev(day_5_down_paths_head_kegg$term_name))

ggplot(day_5_down_paths_head_kegg, aes(x = -log10(p_value), y = term_name, fill = -log10(p_value)))+
  geom_bar(stat = 'identity', width = 0.5, color = 'black')+
  theme(axis.line = element_line(colour = "black"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_blank(),
        panel.background = element_blank(),
        axis.text.y = element_text(size = 11),
        plot.title = element_text(hjust = 1, size = 18))+
  guides(fill="none")+
  #geom_vline(xintercept = -log10(0.01), color = 'orange', linetype = 'dashed', linewidth = 1.1)+
  ylab('')+
  xlab('-log10 p-value')+
  ggtitle('Day 3/4 KEGG paths')

#Day 5 up GO:BP (Fig. S6B)
day_5_up_paths_gobp_head <- day5_up_paths %>% dplyr::arrange(p_value) %>% dplyr::filter(source == 'GO:BP') %>%  head(n = 10)
day_5_up_paths_gobp_head$term_name = factor(day_5_up_paths_gobp_head$term_name, levels = rev(day_5_up_paths_gobp_head$term_name))

ggplot(day_5_up_paths_gobp_head, aes(x = -log10(p_value), y = term_name, fill = -log10(p_value)))+
  geom_bar(stat = 'identity', width = 0.5, color = 'black')+
  theme(axis.line = element_line(colour = "black"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_blank(),
        panel.background = element_blank(),
        axis.text.y = element_text(size = 11),
        plot.title = element_text(hjust = 0, size = 18))+
  guides(fill="none")+
  #geom_vline(xintercept = -log10(0.01), color = 'orange', linetype = 'dashed')+
  ylab('')+
  xlab('-log10 p-value')+
  ggtitle('Day 5 paths')

#Day 5 up KEGG (Fig. S6D)
day_5_up_paths_head_kegg <- day5_up_paths %>% dplyr::arrange(p_value) %>% dplyr::filter(source == 'KEGG') %>%  head(n = 10)
day_5_up_paths_head_kegg$term_name = factor(day_5_up_paths_head_kegg$term_name, levels = rev(day_5_up_paths_head_kegg$term_name))

ggplot(day_5_up_paths_head_kegg, aes(x = -log10(p_value), y = term_name, fill = -log10(p_value)))+
  geom_bar(stat = 'identity', width = 0.5, color = 'black')+
  theme(axis.line = element_line(colour = "black"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_blank(),
        panel.background = element_blank(),
        axis.text.y = element_text(size = 11),
        plot.title = element_text(hjust = 1, size = 18))+
  guides(fill="none")+
  #geom_vline(xintercept = -log10(0.01), color = 'orange', linetype = 'dashed', linewidth = 1.1)+
  ylab('')+
  xlab('-log10 p-value')+
  ggtitle('Day 5 paths')

# - - - - - - - - - - - - - - - - - - - - - - - 
#### Further subclustering of macrophages ####
# - - - - - - - - - - - - - - - - - - - - - - - 

#Get reference dataset of mouse immune cells
mouse_immune_celldex <- fetchReference("immgen", "2024-02-26")

#Convert macrophage data to single cell experiment object
#and run SingleR to predict cell labels
macrophages_wt_infected_sce <- as.SingleCellExperiment(macrophages_wt_infected)

pred.macro <- SingleR(test = macrophages_wt_infected_sce, ref = mouse_immune_celldex,
                      labels = mouse_immune_celldex$label.main)

#Add labels back to seurat object and plot
macrophages_wt_infected$singleR_labels = pred.macro$pruned.labels

#Fig. 8C - new cell annotation UMAP
DimPlot(macrophages_wt_infected, reduction = 'wt.infected.mac.umap', label.size = 8, group.by = 'singleR_labels',
        cols = newCols)+
  ggtitle('')+
  xlab('UMAP 1')+
  ylab('UMAP 2')+
  theme(legend.text=element_text(size=16),
        plot.title = element_text(size = 22))

#Fig. 8D - heatmap of confidence score of new cell assignments
plotScoreHeatmap(pred.macro, 
                 clusters = macrophages_wt_infected$seurat_clusters,
                 order.by = 'clusters',
                 show.labels = FALSE,
                 cluster_rows = FALSE,
                 annotation_col = data.frame(Clusters = macrophages_wt_infected$seurat_clusters),
                 annotation_colors = list(Clusters = c('0' = newCols[[1]], '1' = newCols[[2]], '2' = newCols[[3]], 
                                                       '3' = newCols[[4]], '4' = newCols[[5]], '5' = newCols[[6]],
                                                       '6' = newCols[[7]], '7' = newCols[[8]], '8' = newCols[[9]],
                                                       '9' = newCols[[10]], '10' = newCols[[11]])))

#Fig. 8E - UMAP of macrophage clusters
DimPlot(macrophages_wt_infected, reduction = 'wt.infected.mac.umap', label = FALSE, label.size = 8, cols = newCols)

#Fig. 8F - Bar plot showing each macrophage cluster by timepoint proportion
macrophages_wt_infected[[]] %>% dplyr::group_by(Timepoint, seurat_clusters) %>% 
  dplyr::summarise(total_cells = n()) %>%
  dplyr::group_by(seurat_clusters) %>% 
  mutate(prop = total_cells/sum(total_cells)) %>% 
  ggplot(aes(x = seurat_clusters, y = prop, fill = Timepoint))+
  geom_bar(stat = 'identity', position = 'stack')+
  theme_classic()+
  scale_fill_manual(values = c("#292270","#166DF0", "#6DC3F8"))+
  ylab('Proportion')+
  xlab('')+
  theme(text = element_text(size = 18))

#Fig. 8G - select cluster markers
macro_gene_list <- c('Nos2', 'Arhgap24', 'Fbxl5',  'H2-Ab1', 'H2-Eb1', 'Vcan', 'Lyz2', 'Flt3', 'Cacnb3',
                     'Adgre4', 'Sall1', 'Mrc1', 'C1qa', 'Lgals3', 'Adgre1')

DotPlot(macrophages_wt_infected, macro_gene_list, scale = FALSE)$data  %>% 
  dplyr::mutate(cluster = factor(id, levels = seq(10,0))) %>% 
  ggplot(aes(x = features.plot, y = cluster, size = pct.exp, fill = avg.exp.scaled))+
  geom_point(pch = 21)+
  theme_classic()+
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        text = element_text(size = 18))+
  scale_fill_gradientn(colours = c('white', '#FFD991', '#FF7530', '#FF4024'), 
                       values = c(0, 0.3, 0.6, 1))+
  scale_size(range = c(0, 7))+
  ylab('Cluster')+
  xlab('')

#Fig. 8H - Perivascular macrophage markers dot plot

perivascular_gene_list <- c('Lyve1', 'Mrc1', 'Pf4', 'Cd163')

#Add infected macrophage cluster labels to all macrophage data,
#so mock can be included in plot

wt_cerebrum_macrophages <-  subset(ParseSeuratObj_int, Treatment %in% c('PBS', 'rLGTV') & Organ == 'Cerebrum' & 
                                     Genotype == 'WT' & manualAnnotation == 'Macrophage/Monocytes')

custom_clusters_inf <- macrophages_wt_infected[[]][c('seurat_clusters')] %>% rownames_to_column(var = 'cell_label')
colnames(custom_clusters_inf)[[2]] = 'custom_clusters'

wt_cerebrum_macrophages_meta <- wt_cerebrum_macrophages[[]] %>% rownames_to_column(var = 'cell_label') %>% 
  dplyr::left_join(custom_clusters_inf, by = 'cell_label') %>% 
  dplyr::mutate(custom_clusters = as.character(custom_clusters)) %>% 
  dplyr::mutate(custom_clusters = ifelse(Treatment == 'PBS', yes = 'mock', no = custom_clusters)) %>% 
  dplyr::mutate(custom_clusters = factor(custom_clusters, levels = c('0', '1', '2', '3', '4', '5', '6', '7', '8',
                                                                     '9', '10', 'mock')))
wt_cerebrum_macrophages[[]] <- wt_cerebrum_macrophages_meta

DotPlot(wt_cerebrum_macrophages, c(perivascular_gene_list, 'Adgre1'), scale = FALSE, group.by = 'custom_clusters')$data  %>% 
  dplyr::mutate(cluster = c(factor(id, levels = rev(c('0', '1', '2', '3', '4', '5', '6', '7', '8',
                                                      '9', '10', 'mock'))))) %>% 
  ggplot(aes(x = features.plot, y = cluster, size = pct.exp, fill = avg.exp.scaled))+
  geom_point(pch = 21)+
  theme_classic()+
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        text = element_text(size = 18))+
  scale_fill_gradientn(colours = c('white', '#FFD991', '#FF7530', '#FF4024'), 
                       values = c(0, 0.3, 0.6, 1))+
  scale_size(range = c(0, 7))+
  ylab('Cluster')+
  xlab('')

# - - - - - - - - - - - - - - - - - - - - - - 
#### Trajectory analysis of macrophages ####
# - - - - - - - - - - - - - - - - - - - - - - 

macrophages_wt_infected_m <- as.cell_data_set(macrophages_wt_infected)
macrophages_wt_infected_m <- reduce_dimension(macrophages_wt_infected_m)
macrophages_wt_infected_m <- cluster_cells(macrophages_wt_infected_m)
macrophages_wt_infected_m <- learn_graph(macrophages_wt_infected_m, 
                                         learn_graph_control = list(minimal_branch_len=5))

plot_cells(macrophages_wt_infected_m, label_cell_groups = FALSE,  
           color_cells_by = "Timepoint")

# a helper function to identify the root principal points:
get_earliest_principal_node <- function(cds, seurat_clusters = 2){
  cell_ids <- which(colData(cds)[, "seurat_clusters"] == seurat_clusters)
  
  closest_vertex <-
    cds@principal_graph_aux[["UMAP"]]$pr_graph_cell_proj_closest_vertex
  closest_vertex <- as.matrix(closest_vertex[colnames(cds), ])
  root_pr_nodes <-
    igraph::V(principal_graph(cds)[["UMAP"]])$name[as.numeric(names
                                                              (which.max(table(closest_vertex[cell_ids,]))))]
  
  root_pr_nodes
}

macrophages_wt_infected_m <- order_cells(macrophages_wt_infected_m, 
                                         root_pr_nodes=get_earliest_principal_node(macrophages_wt_infected_m))

#Plot on same UMAP coordinates as previous UMAPs
macrophages_wt_infected_m@int_colData@listData$reducedDims$UMAP <- macrophages_wt_infected@reductions$wt.infected.mac.umap@cell.embeddings

trajectory_plot <- plot_cells(macrophages_wt_infected_m,
                              color_cells_by = "seurat_clusters",
                              label_cell_groups=FALSE,
                              label_leaves=TRUE,
                              label_branch_points=FALSE,
                              graph_label_size=5,
                              cell_size = 0.6)+
  scale_color_manual(values = newCols)+
  theme(axis.ticks = element_blank(),
        axis.text = element_blank())+
  guides(color=guide_legend(override.aes=list(size=8)))

trajectory_plot$layers[[1]]$aes_params$colour <- 'transparent'
trajectory_plot

