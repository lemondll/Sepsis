mouse_mon=import("E:\\服务器E盘\\0.自己自己\\巨噬单核内皮合并\\Mon.rds")
human_mon=import("E:\\服务器E盘\\2025-血-人-CD4-naive\\bind_result\\mon_data_bbknn.rds")

Lemondll::hmORmh_tran(type="mh",rownames(mouse_mon)) -> mouse_gene
mouse_gene[mouse_gene$new %in% rownames(human_mon),] -> mouse_gene

mouse_mon@assays$RNA@counts[mouse_gene$gene,] -> mouse_count
human_mon@assays$RNA@counts[unique(mouse_gene$new),] -> human_count
human_count_copy=human_count

ids <- mouse_gene$new[match(rownames(mouse_count),mouse_gene$gene)]
keep_rows <- which(!duplicated(ids))
mouse_count_duplicated <- mouse_count[keep_rows, ]
rownames(mouse_count_duplicated)=mouse_gene$new[match(rownames(mouse_count_duplicated),mouse_gene$gene)]

mouse_data_reference=AddMetaData(CreateSeuratObject(counts = mouse_count_duplicated),mouse_mon@meta.data)
human_data_query=AddMetaData(CreateSeuratObject(counts = human_count),human_mon@meta.data %>%
                               as.data.frame() %>% tibble::rownames_to_column("id") %>%
                               dplyr::select(1,2,5) %>% setNames(c("id","sample","group")) %>%
                               tibble::column_to_rownames("id"))


mouse_data_reference_3=SCTransform(mouse_data_reference,variable.features.n = 3000)
human_data_query_3=SCTransform(human_data_query,variable.features.n = 3000)


shared_features <- intersect(
  VariableFeatures(mouse_data_reference_3),
  VariableFeatures(human_data_query_3)
)

anchors <- FindTransferAnchors(reference = mouse_data_reference_3,
                               query = human_data_query_3,
                               normalization.method = "SCT",
                               recompute.residuals = TRUE,
                               reference.assay = NULL,
                               query.assay = NULL,
                               reduction = "pcaproject",
                               project.query = FALSE,
                               features = shared_features,
                               scale = TRUE,
                               npcs = 30,
                               dims = 1:30)

predictions <- TransferData(anchorset = anchors,
                            refdata = mouse_data_reference_3$state)
human_data_query_3 <- AddMetaData(object = human_data_query_3, metadata = predictions)
human_data_query_3@meta.data %>% tibble::rownames_to_column("id") -> metadata_3
export(metadata_3,"E:\\2025-血-人-CD4-naive\\bind_result\\SCT-TransferData-metada.xlsx")
