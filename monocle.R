if(T){
  dir.create(file.path(output,"3.monocle"))
  s.genes=c("Mcm5","Pcna","Tyms","Fen1","Mcm7","Mcm4","Rrm1","Ung","Gins2","Mcm6","Cdca7",
            "Dtl","Prim1","Uhrf1","Cenpu","Hells","Rfc2","Polr1b","Nasp","Rad51ap1","Gmnn","Wdr76",
            "Slbp","Ccne2","Ubr7","Pold3","Msh2","Atad2","Rad51","Rrm2","Cdc45,Cdc6","Exo1",
            "Tipin","Dscc1","Blm","Casp8ap2","Usp1","Clspn","Pola1","Chaf1b","Mrpl36","E2f8")
  g2m.genes=c("Hmgb2","Cdk1","Nusap1","Ube2c","Birc5","Tpx2","Top2a","Ndc80","Cks2","Nuf2","Cks1b","Mki67",
              "Tmpo","Cenpf","Tacc3","Pimreg","Smc4","Ccnb2","Ckap2l","Ckap2","Aurkb","Bub1","Kif11","Anp32e",
              "Tubb4b","Gtse1","Kif20b","Hjurp","Cdca3","Jpt1","Cdc20","Ttk","Cdc25c","Kif2c","Rangap1","Ncapd2",
              "Dlgap5","Cdca2","Cdca8","Ect2","Kif23","Hmmr","Aurka","Psrc1","Anln","Lbr","Ckap5","Cenpe",
              "Ctcf","Nek2","G2e3","Gas2l3","Cbx5","Cenpa")
  load(file.path(output,"1.scRNA_seq","Mac-11_sham-clp6-48.Rdata"))
  seuratData=sce_combined


  seuratData <- CellCycleScoring(seuratData,
                                 s.features = s.genes,
                                 g2m.features = g2m.genes,
                                 set.ident = TRUE,assay="RNA")


  feature_sheet=data.frame(row.names = rownames(seuratData@assays$RNA@counts),
                           gene_short_name=rownames(seuratData@assays$RNA@counts))
  pd <- new("AnnotatedDataFrame", data = seuratData@meta.data)
  fd <- new("AnnotatedDataFrame", data =feature_sheet)
  HSMM=newCellDataSet(seuratData@assays$RNA@counts,
                      phenoData = pd,
                      featureData = fd,
                      lowerDetectionLimit=0.5,
                      expressionFamily=negbinomial.size())
  HSMM <- detectGenes(HSMM, min_expr = 0.1)
  HSMM <- estimateSizeFactors(HSMM)
  HSMM <- estimateDispersions(HSMM)
  disp_table <- dispersionTable(HSMM)
  HSMM <- HSMM[, pData(HSMM)$num_genes_expressed > 500]
  HSMM <- HSMM[fData(HSMM)$num_cells_expressed > 50, ]
  HSMM_ordering_genes <- subset(disp_table, mean_expression >= 0.1 & dispersion_empirical >= 1 * dispersion_fit)$gene_id
  HSMM <-setOrderingFilter(HSMM,ordering_genes = HSMM_ordering_genes)
  HSMM <-reduceDimension(HSMM,max_components = 2,
                         reduction_method = 'DDRTree',
                         residualModelFormulaStr = "~Size_Factor"
  )
  HSMM <- orderCells(HSMM)

  mycds<-HSMM
  save(mycds,file = file.path(output,"3.monocle","MAC_monocle.Rdata"))


  # load(file.path(output,"3.monocle","MAC_monocle.Rdata"))
  pdf(file.path(output,"3.monocle","Monocle_Pseudotime.pdf"),width = 6,height = 5)
  plot_cell_trajectory(mycds, color_by = "Pseudotime")
  dev.off()
  pdf(file.path(output,"3.monocle","Monocle_Sample.pdf"),width = 6,height = 5)
  plot_cell_trajectory(mycds, color_by="sample")
  dev.off()
  pdf(file.path(output,"3.monocle","Monocle_State.pdf"),width = 6,height = 5)
  plot_cell_trajectory(mycds, color_by = "State")
  dev.off()
  pdf(file.path(output,"3.monocle","Monocle_celltype.pdf"),width = 6,height = 5)
  plot_cell_trajectory(mycds, color_by = "RNA_snn_res.0.3")
  dev.off()
  pdf(file.path(output,"3.monocle","Monocle_celltype_split.pdf"),width = 10,
      height = ceiling(length(unique(pData(mycds)$RNA_snn_res.0.3))/4)*2.5)
  plot_cell_trajectory(mycds, color_by = "RNA_snn_res.0.3",show_backbone = T) +
    facet_wrap(~RNA_snn_res.0.3, nrow = ceiling(length(unique(pData(mycds)$RNA_snn_res.0.3))/4),
               ncol = 4)
  dev.off()

  # 求差异
  diff_test_res <- differentialGeneTest(mycds,
                                        fullModelFormulaStr = "~sm.ns(Pseudotime)",
                                        cores = 4);gc()
  save(diff_test_res,file=file.path(output,"3.monocle","MAC_differentialGeneTest_diffgene.RData"))

  # 拟时序上展示cytotrace结果
  mac_cytotrace=import(file.path(output,"3.CytoTRACE","CytoTRACEoutput/CytoTRACE_plot_table.txt"))


  library(ggrastr);library(ggplot2)
  data_df <- t(reducedDimS(mycds)) %>% as.data.frame() %>%
    select_(Component1 = 1, Component2 = 2) %>% tibble::rownames_to_column("Cells") %>%
    mutate(pData(mycds)[, "State"], pData(mycds)[, "Pseudotime"]) %>%
    inner_join(mac_cytotrace %>% select(V1,CytoTRACE),
               by=c("Cells"="V1"))
  ggplot() +
    geom_point_rast(data = data_df,
                    aes(x = Component1, y = Component2, color = CytoTRACE),
                    size = 0.5) +
    viridis::scale_color_viridis() +
    theme_bw() -> pp
  ggsave(plot = pp,filename = file.path(output,"3.monocle","Monocle_CytoTRACE.pdf"),
         width = 5,height = 3.5)
  gc()
}

if(T){
  dir.create(file.path(output,"5.monocle_heatmap"))
  library(ComplexHeatmap)
  load(file.path(output,"3.monocle","MAC_monocle.Rdata"))
  HSMM=mycds
  load(file.path(output,"3.monocle","MAC_differentialGeneTest_diffgene.RData"))
  diff_test_res=diff_test_res[diff_test_res$use_for_ordering,]
  diff_test_res=diff_test_res[diff_test_res$qval<0.01,]


  sig_gene_names <- row.names(diff_test_res)
  length(sig_gene_names)


  annotation_col=data.frame(row.names =rownames(pData(HSMM)),
                            sample=pData(HSMM)$sample,
                            State=pData(HSMM)$State,
                            Phase=pData(HSMM)$Phase)
  annot_df_col=pData(HSMM)[,c("sample","Phase","Pseudotime")] %>%
    as.data.frame() %>% tibble::rownames_to_column("id")
  newdata <- data.frame(Pseudotime = seq(min(pData(HSMM)$Pseudotime),
                                         max(pData(HSMM)$Pseudotime), length.out = 100))
  breaks <- newdata$Pseudotime
  labels <- cut(annot_df_col$Pseudotime, breaks = breaks, right = FALSE, labels = FALSE)
  annot_df_col$scale_Pseudotime=labels
  newdata %>% tibble::rownames_to_column("id") %>%
    export(.,file.path(output,"5.monocle_heatmap","cut_Pseudotime.txt"))


  # 颜色参数
  column_color2=c("State 1"="#64abc0",
                  "State 2"="#fab37f",
                  "State 3"="#e98741",
                  "State 4"="#82c785")
  top_anno_col=HeatmapAnnotation(df=newdata,
                                 col=list(
                                   Pseudotime=circlize::colorRamp2(c(0, max(newdata$Pseudotime)), c("white","darkgreen"))
                                 ))

  My_monocle_plot_pseudotime_heatmap(HSMM[sig_gene_names,],
                                     cluster_rows = T,
                                     num_clusters=1,
                                     show_rownames=F,cores = 8,
                                     hclust_method = "ward.D2") -> heatmap_matrix_return
  gc()
  export(heatmap_matrix_return %>% as.data.frame() %>%
           tibble::rownames_to_column("id"),file.path(output,"5.monocle_heatmap","heatmap_matrix_return.txt"))
  bks <- seq(-3.1, 3.1, by = 0.1)
  hmcols <- blue2green2red(length(bks) - 1)
  heatmap_matrix=heatmap_matrix_return
  max_ind=apply(heatmap_matrix,1,function(x){a=order(x,decreasing = T)[1:20];xcol=ncol(heatmap_matrix);
  s1=sum(sapply(a,function(y){y<0.15*xcol}))
  s2=sum(sapply(a,function(y){y>=0.15*xcol&y<0.5*xcol}))
  s3=sum(sapply(a,function(y){y>=0.5*xcol&y<0.85*xcol}))
  s4=sum(sapply(a,function(y){y>=0.85*xcol}))
  return(paste0("cluster",which.max(c(s1,s2,s3,s4))))
  })

  max_ind=factor(max_ind,levels = paste0("cluster",1:4))
  heatmapresult=Heatmap(as.matrix(heatmap_matrix), name = "scaledata",
                        cluster_rows = T,
                        cluster_columns = F,
                        # top_annotation = anno_col,
                        use_raster=T,
                        # column_split = annot_df_col$type,
                        row_split= max_ind,
                        # left_annotation = anno_row,
                        show_column_dend = F, show_row_dend = F,
                        clustering_distance_rows='euclidean', show_row_names = F,show_column_names = F,
                        col=hmcols,
                        #column_dend_height = unit(40, "mm"),#row_names_gp = gpar(fontsize=10),
                        row_km = 1)
  heatmapresult

  r.dend=column_dend(heatmapresult)
  rc1.list=row_order(heatmapresult)
  names(rc1.list)=paste0(names(rc1.list),".")
  c.order=do.call("c",rc1.list)
  allcell=data.frame(cell=rownames(heatmap_matrix)[c.order],cellcluster=names(c.order))
  allcell$cellcluster2=gsub("[.].*","",allcell$cellcluster)
  allcell$newcluster=allcell$cellcluster2
  heatmap_matrix1=heatmap_matrix[allcell$cell,]
  heatmapresult=Heatmap(as.matrix(heatmap_matrix1), name = "scaledata", cluster_rows = T,
                        cluster_columns = F,
                        # top_annotation = anno_col,
                        use_raster=T,
                        row_split= allcell$newcluster,
                        show_column_dend = F, show_row_dend = F,
                        clustering_distance_rows='euclidean', show_row_names = F,show_column_names = F,
                        col=hmcols,
                        column_dend_height = unit(40, "mm"),#row_names_gp = gpar(fontsize=10),
                        row_km = 1)
  r.dend=column_dend(heatmapresult)
  rc1.list=row_order(heatmapresult)
  names(rc1.list)=paste0(names(rc1.list),".")
  c.order=do.call("c",rc1.list)
  allcell2=data.frame(cell=rownames(heatmap_matrix1)[c.order],cellcluster=names(c.order))
  allcell2$cellcluster2=gsub("[.].*","",allcell2$cellcluster)
  allcell2$cellcluster2=factor(allcell2$cellcluster2,levels = paste0("cluster",1:4))
  heatmap_matrix2=heatmap_matrix1[allcell2$cell,]


  state_info=c(rep("State 1",15),rep("State 2",35),rep("State 3",35),rep("State 4",15))
  newdata2=data.frame(state=state_info)
  bottom_anno_col=HeatmapAnnotation(df=newdata2,
                                    col=list(
                                      state=column_color2
                                    ))
  heatmapresult=Heatmap(as.matrix(heatmap_matrix2), name = "scaledata", cluster_rows = F,
                        cluster_columns = F,
                        top_annotation = top_anno_col,
                        bottom_annotation = bottom_anno_col,
                        use_raster=T,
                        # column_split = annot_df_col$type,
                        row_split= allcell2$cellcluster2,
                        # left_annotation = anno_row,
                        show_column_dend = F, show_row_dend = F,
                        clustering_distance_rows='euclidean', show_row_names = F,show_column_names = F,
                        # col = c(colorRampPalette(c("grey60", "white"))(10), colorRampPalette(c(RColorBrewer::brewer.pal(9, "YlOrRd")))(60)),
                        col=hmcols,
                        column_dend_height = unit(40, "mm"),#row_names_gp = gpar(fontsize=10),
                        row_km = 1)
  dev.new()
  pdf(file.path(output,"5.monocle_heatmap","Heatmap_State_Pseudotime.pdf"),width = 6,height = 8)
  draw(heatmapresult)
  decorate_heatmap_body("scaledata", {
    grid.lines(x = unit(0.15, "npc"), y = unit(c(-10, 1), "npc"),
               gp = gpar(col = "grey50", lwd = 2, lty=2))
    grid.lines(x = unit(0.5, "npc"), y = unit(c(-10, 1), "npc"),
               gp = gpar(col = "grey50", lwd = 2, lty=2))
    grid.lines(x = unit(0.85, "npc"), y = unit(c(-10, 1), "npc"),
               gp = gpar(col = "grey50", lwd = 2, lty=2))
  })
  dev.off()


  annot_df_col$scale_Pseudotime[is.na(annot_df_col$scale_Pseudotime)]=100
  id_state=inner_join(annot_df_col,
                      data.frame(id=1:100, state=state_info),
                      by=c("scale_Pseudotime"="id")) %>%
    dplyr::select(id,state)
  export(id_state,file.path(output,"5.monocle_heatmap","cell_id_State.txt"))
  export(allcell2,file.path(output,"5.monocle_heatmap","Heatmap_cell_id.txt"))
}
