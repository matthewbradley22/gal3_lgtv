library(Seurat)
library(ggplot2)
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

#Fig 9A - resident cell proportions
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

#Fig 9B - microglia UMAP by treatment and time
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

#Fig 9C - UMAP by cluster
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


