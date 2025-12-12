library(SCopeLoomR)
library(SCENIC)

output="D:\\DLL\\My.Sepsis\\part3\\pyscenic\\Mac_sham-clp6-48h_output"
loom <- open_loom(file.path(output,'result_SCENIC.loom'))
regulons_incidMat <- get_regulons(loom, column.attr.name="Regulons")
regulons <- regulonsToGeneLists(regulons_incidMat)
regulonAUC <- get_regulons_AUC(loom,column.attr.name='RegulonsAUC')
regulonAucThresholds <- get_regulon_thresholds(loom)
close_loom(loom)

seurat.data=rio::import("D:\\DLL\\My.Sepsis\\0.Mm_data\\Mac-11_clp6-48.rds")

sub_regulonAUC <- regulonAUC[,match(colnames(seurat.data),colnames(regulonAUC))]
cellClusters <- data.frame(row.names = colnames(seurat.data), celltype = as.character(seurat.data$state))  ## 细胞类型列名
save(sub_regulonAUC,cellClusters,seurat.data,file = file.path(output,'for_rss_and_visual.Rdata'))
load(file.path(output,'for_rss_and_visual.Rdata'))
getAUC(sub_regulonAUC)[,]  %>% t() %>%
  as.data.frame() %>%
  tibble::rownames_to_column("id") -> plot_da
color.df=c("State1"="#64abc0",
           "State2"="#fab37f",
           "State3"="#e98741",
           "State4"="#82c785")
load(file.path("D:\\DLL\\My.Sepsis\\part1\\monolce/Mac-11_sham-clp6-48//","3.monocle","plot_data.Rdata"))
if(T){
  inner_join(df,plot_da,by=c("id"="id")) -> df
  df %>%
    dplyr::select(Pseudotime,sample,state_info,colnames(df)[-c(1:4)]) %>%
    tidyr::pivot_longer(cols = -c("Pseudotime","sample","state_info"),
                        names_to = "Pathway",
                        values_to = "value") -> df1

  for(i in unique(df1$Pathway)){

    plot_da_i=filter(df1,Pathway==i)

    ggplot(plot_da_i,aes(x=Pseudotime,y=value,fill=Pathway,color=Pathway))+
      geom_point(size=0,alpha=0)+
      stat_smooth(se=FALSE,size=1.2)+
      scale_x_continuous(expand = c(0.001,0))+
      labs(y="Enrichment score",x="Pseudotime")+
      theme_bw()+
      theme(plot.title = element_text(hjust = 0.5),
            axis.title.x = element_text(colour = "black",size = 12),
            axis.title.y = element_text(colour = "black",size = 12),
            axis.text.x = element_text(colour = "black",size = 10),
            axis.text.y = element_text(colour = "black",size = 10),
            panel.border = element_rect(colour = "black",size = 1),
            panel.grid = element_blank(),
            axis.line = element_line(size=1,colour = 'black'),
            legend.position = "None")+
      geom_vline(data = NULL, xintercept = rect.data$xmin[-1], color="grey50",lty=2) -> p1

    ggplot(data = rect.data)+
      geom_rect(aes(xmin = xmin,xmax = xmax,
                    ymin = 0, ymax = y,fill=State))+
      geom_text(aes(x=label.x,y=y/2,label=State,size=10)) +
      scale_x_continuous(expand = c(0.001,0))+
      scale_fill_manual(values = color.df)+
      theme_void()+
      theme(legend.position = "None") -> p2

    ggplot(data=data.frame(name=i,xmin=0,
                           xmax=max(df$Pseudotime),y=0.1) %>%
             mutate(label.x=xmin+((xmax-xmin)/2)))+
      geom_rect(aes(xmin = xmin,xmax = xmax,
                    ymin = 0, ymax = y),color="black",fill="#FFFFFF",size=1) +
      geom_text(aes(x=label.x,y=y/2,label=name,size=10)) +
      scale_x_continuous(expand = c(0.001,0))+
      theme_void()+
      theme(legend.position = "None") -> p3

    p3/p2/p1+patchwork::plot_layout(heights = c(1,1,9),ncol = 1,nrow = 3) -> p4
    ggsave(plot=p4,
           file.path("D:\\DLL\\My.Sepsis\\part3\\pyscenic\\Mac_sham-clp6-48h_plot_TF/",paste0("Value_",i,".pdf")),
           width = 5,height = 4)
    print(i)
  }
}



selectedResolution <- "celltype"
cellsPerGroup <- split(rownames(cellClusters),cellClusters[,selectedResolution])
sub_regulonAUC <- sub_regulonAUC[onlyNonDuplicatedExtended(rownames(sub_regulonAUC)),]
regulonActivity_byGroup <- sapply(cellsPerGroup,function(cells)rowMeans(getAUC(sub_regulonAUC)[,cells]))
regulonActivity_byGroup_Scaled <- t(scale(t(regulonActivity_byGroup),center = T, scale=T))
regulonActivity_byGroup_Scaled=na.omit(regulonActivity_byGroup_Scaled)
save(sub_regulonAUC,regulonActivity_byGroup_Scaled,file = file.path(output,'Activity-for_rss_and_visual.Rdata'))


rss <- calcRSS(AUC=getAUC(sub_regulonAUC),cellAnnotation=cellClusters[colnames(sub_regulonAUC), selectedResolution])
rss=na.omit(rss)
export(rss,file.path(output,"TF-dotplot_plot.data.txt"),col.names=T,row.names=T)
rssPlot <- plotRSS(rss)
rssPlot$df %>%
  filter(RSS>0.25) %>%
  filter(Z>1.5) %>%
  dotHeatmap(var.x = "cellType", var.y = "Topic",
             var.size = "RSS", min.size = 0, max.size = 5, var.col = "Z")


rssPlot$df %>%
  filter(RSS>0.25) %>%
  filter(Z>1.5) %>%
  ggplot(aes(x = cellType, y = Topic)) +
  geom_point(aes(size = RSS, color = Z), alpha = 1) +
  geom_text(aes(label = Topic), vjust = 2, size = 4, check_overlap = TRUE) +
  scale_color_gradientn(colours = rev(c("#307e7e", "#3b8686", "#65a48d", "#7ab390", "#a5d297"))) +
  scale_size_continuous(range = c(3, 6)) +
  labs(x = "", y = "", color = "Z Value", size = "RSS") +
  theme_bw() +
  theme(
    axis.text = element_text(color="black",size = 12),
    panel.grid.major = element_line(color = "grey90")
  ) -> p
ggsave(plot = rssPlot$plot,filename = file.path(output,"TF-dotplot_plot.pdf"),width = 4,height = 10)
