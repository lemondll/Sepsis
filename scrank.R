load("mon-CCL5.Rdata")
object=obj;point_size = 0.5;reduction <- "umap"
perb_score <- object@cell_type_rank
seuratObj <- object@data$seuratObj
reduc <- Seurat::Embeddings(seuratObj, reduction = reduction) %>% data.frame()
celltype_ <- unique(object@para$ct.keep)
cells <- object@meta$rawmeta %>% dplyr::filter(.data[[object@para$cell_type]] %in%
                                                 celltype_) %>% rownames(.)
labels <- object@meta$rawmeta %>% dplyr::filter(.data[[object@para$cell_type]] %in%
                                                  celltype_) %>% dplyr::pull(.data[[object@para$cell_type]])
reduc <- reduc[cells, ]
reduc <- reduc %>% mutate(cluster = labels)
plt_data <- reduc %>% dplyr::left_join(perb_score %>% tibble::rownames_to_column("cluster"), by = "cluster")
colnames(plt_data)[1:2] <- c("Dim1", "Dim2")
highlight_label <- perb_score %>% arrange(desc(fill)) %>% rownames(.)
highlight <- plt_data %>% filter(cluster %in% highlight_label) %>%
  group_by(cluster) %>% summarise(Dim1 = median(Dim1), Dim2 = median(Dim2))

p <- ggplot(data = plt_data, aes(x = Dim1, y = Dim2, fill = cluster)) +
  geom_point(size = point_size, aes(color = `top_rank%`)) +
  ggtext::geom_richtext(data = highlight,
                        aes(x = Dim1, y = Dim2,
                            label = cluster),
                        fill = "white",        # 背景填充色
                        label.color = "black", # 边框颜色
                        label.padding = unit(0.15, "lines"),
                        label.size = 0.25,     # 边框线宽
                        size = 5,
                        color = "black",         # 字体颜色
                        label.r = unit(0.1, "lines")) + # 圆角边框
  guides(fill = "none",
         color = guide_colorbar(nbin = 20, raster = FALSE, ticks = FALSE, title.position = "top", title.hjust = 0.5)) +
  theme_bw() +
  theme(aspect.ratio = 1,
        axis.text = element_blank(),
        axis.ticks = element_blank(),
        plot.title = element_blank(),
        panel.grid = element_blank(),
        legend.position = "right",
        panel.border = element_rect(color = "black"),
        legend.justification = "top",
        legend.text = element_text(size = 5),
        legend.title = element_text(size = 7.5),
        legend.key.size = unit(0.25, "lines"),
        legend.key.width = unit(0.4, "lines")) +
  viridis::scale_color_viridis(name = "Rank (%)",
                               labels = c(0, 100),
                               limits = c(0, 1),
                               breaks = c(0,1),
                               na.value = "white")
perb_score %>% as.data.frame() %>% tibble::rownames_to_column("id") %>%
  export(.,"MAC-Ccl5.scRNA-seq.txt")
ggsave(plot = p,filename = "MAC-Ccl5.scRNA-seq.pdf",width = 6,height = 5)
