if(T){
  color.df=c("State 1"="#64abc0",
             "State 2"="#fab37f",
             "State 3"="#e98741",
             "State 4"="#82c785")
  info=import(file.path(output,"5.monocle_heatmap","cell_id_State.txt"))
  load(file.path(output,"1.scRNA_seq","Mac-11_sham-clp6-48.Rdata"))
  da=sce_combined
  da@meta.data=left_join(da@meta.data %>% as.data.frame() %>%
                           tibble::rownames_to_column("id"),
                         info,by=c("id"="id")) %>%
    tibble::column_to_rownames("id")
  DimPlot(da,group.by = "state",label = T)+
    scale_color_manual(values = color.df)-> p
  ggsave(plot = p,filename = file.path(output,"5.monocle_heatmap","Umap_state1-4.pdf"),width = 6,height = 5)


  table(da$sample,da$state) %>% as.data.frame() -> prop
  prop %>% group_by(Var1) %>% summarise(cell_count = sum(Freq)) %>%
    inner_join(prop,by=c("Var1"="Var1")) %>%
    mutate(percent=round(Freq/cell_count,4)*100,
           percent1=paste0(round(Freq/cell_count,4)*100,"%")) -> plot.da
  plot.da$Var1=factor(x=plot.da$Var1,levels = c("sham","clp6h","clp24h","clp48h"))
  ggplot(data = plot.da, aes(x = Var2, y = percent, fill = Var1)) +
    geom_bar(stat = "identity", width=0.8,aes(group=Var1),position="fill")+
    theme_bw()+
    labs(x="",y="Cell proportion",fill="")+
    scale_y_continuous(expand = c(0,0))+
    theme(panel.grid =element_blank(),
          axis.text = element_text(size=12, colour = "black"),
          axis.title.y = element_text(size=12, colour = "black"),
          # legend.position = "top",
          axis.text.x = element_text()) -> p1
  ggplot(data = plot.da, aes(x = Var1, y = percent, fill = Var2)) +
    geom_bar(stat = "identity", width=0.8,aes(group=Var2),position="fill")+
    theme_bw()+scale_fill_manual(values = color.df)+
    labs(x="",y="Cell proportion",fill="")+
    scale_y_continuous(expand = c(0,0))+
    theme(panel.grid =element_blank(),
          axis.text = element_text(size=12, colour = "black"),
          axis.title.y = element_text(size=12, colour = "black"),
          # legend.position = "top",
          axis.text.x = element_text()) -> p2
  ggsave(plot = p1+p2,filename = file.path(output,"5.monocle_heatmap","State_cellpercent.pdf"),width = 9,height = 4)
}



if(T){
  df=pData(HSMM) %>%
    dplyr::select(Pseudotime,sample) %>%
    tibble::rownames_to_column("id") %>%
    arrange(Pseudotime)

  cbind(tibble::rownames_to_column(newdata,"id"),as.data.frame(state_info)) -> state_info
  state_info$id=as.numeric(state_info$id)
  state_info %>%
    group_by(state_info) %>%
    summarize(
      first_position = dplyr::first(id),
      last_position = dplyr::last(id),
      first_pseudotime = dplyr::first(Pseudotime),
      last_pseudotime = dplyr::last(Pseudotime)
    ) -> rect.info
  for (i in 1:(nrow(rect.info) - 1)) {
    adjustment <- (rect.info$first_pseudotime[i+1] - rect.info$last_pseudotime[i]) / 2
    rect.info$last_pseudotime[i] <- rect.info$last_pseudotime[i] + adjustment
    rect.info$first_pseudotime[i+1] <- rect.info$first_pseudotime[i+1] - adjustment
  }

  inner_join(annot_df_col,state_info,by=c("scale_Pseudotime"="id")) -> state_info
  inner_join(df,dplyr::select(state_info,id,state_info),by=c("id")) -> df
  df$state_info=purrr:::map(df$state_info,~str_replace(.," ","")) %>% unlist()

  rect.data=data.frame(State=c("State1","State2","State3","State4"),
                       xmin=rect.info$first_pseudotime,
                       xmax=rect.info$last_pseudotime,
                       y=c(0.1,0.1,0.1,0.1)) %>%
    rowwise() %>%
    mutate(label.x=xmin+((xmax-xmin)/2)) %>% ungroup()


  save(list = c("df","state_info","rect.data"),
       file = file.path(output,"3.monocle","plot_data.Rdata"))

  color.df=c("State1"="#64abc0",
             "State2"="#fab37f",
             "State3"="#e98741",
             "State4"="#82c785")

  ggplot(df,aes(x=Pseudotime,col=state_info,fill=state_info))+geom_density(col=NA,size=1)+
    scale_color_manual(values = color.df)+
    scale_fill_manual(values = color.df) +
    scale_x_continuous(expand = c(0.001,0))+
    labs(y="Density")+
    theme_bw()+
    theme(plot.title = element_text(hjust = 0.5),
          axis.title.x = element_text(colour = "black",size = 12),
          axis.title.y = element_text(colour = "black",size = 12),
          axis.text.x = element_text(colour = "black",size = 10),
          axis.text.y = element_text(colour = "black",size = 10),
          panel.border = element_blank(),
          panel.grid = element_blank(),
          # legend.position = "None",
          axis.line = element_line(size=1,colour = 'black'))+
    facet_wrap(~state_info,nrow = length(unique(df$state_info)),scales = 'free_y')+
    geom_line(stat='density')+
    theme(strip.background = element_rect(fill = NA,size = 0.5),
          strip.text = element_blank()) +
    geom_vline(data = NULL, xintercept = rect.data$xmin[-1], color="grey50",lty=2) -> p1


  ggplot(data = rect.data)+
    geom_rect(aes(xmin = xmin,
                  xmax = xmax,
                  ymin = 0, ymax = y,fill=State))+
    geom_text(aes(x=label.x,y=y/2,label=State,size=10)) +
    scale_x_continuous(expand = c(0.001,0))+
    scale_fill_manual(values = color.df)+
    theme_void()+
    theme(legend.position = "None") -> p2
  library(ggplot2)
  library(patchwork)
  p2/p1+ patchwork::plot_layout(heights = c(1,9),ncol = 1,nrow = 2) -> p3
  ggsave(plot=p3,
         file.path(output,"3.monocle","monocle_山脊图.pdf"),
         width = 6,height = 4)
}




if(T){
  ggplot(plot_da,aes(x=Pseudotime,y=value,fill=Pathway,color=Pathway))+
    geom_point(size=0,alpha=0)+
    stat_smooth(se=FALSE,size=1.2)+
    # ggpubr::stat_cor(label.x.npc = "middle")+
    # ggpubr::stat_regline_equation(aes(label =  paste(..eq.label.., ..rr.label.., sep = "~~~~")),
    #                               label.x.npc = "middle")+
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
          legend.position = "right")+
    geom_vline(data = NULL, xintercept = rect.data$xmin[-1], color="grey50",lty=2)-> p1

  ggplot(data = rect.data)+
    geom_rect(aes(xmin = xmin,xmax = xmax,
                  ymin = 0, ymax = y,fill=State))+
    geom_text(aes(x=label.x,y=y/2,label=State,size=10)) +
    scale_x_continuous(expand = c(0.001,0))+
    scale_fill_manual(values = color.df)+
    theme_void()+
    theme(legend.position = "None") -> p2

  ggplot(data=data.frame(name="Pattern",xmin=0,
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
         file.path(output,"inf_meta_diff_old_death",paste0("Value_",score_type,"_",i,".pdf")),
         width = if_else(length(unique(plot_da$Pathway))>12,
                         8+ceiling(length(unique(plot_da$Pathway))/12)*2,
                         8),height = 4)
}




if(T){
  diff=import("D:\\DLL\\My.Sepsis\\part5-联合血液单核细胞\\which_state\\sample_SS_Vs_HE.diffgene.xlsx") %>%
    filter(grepl("State 3-Clp48",type)) %>%
    mutate(change=ifelse(p_val_adj < 0.05 & abs(avg_log2FC) > 0.5,
                         ifelse(avg_log2FC > 0.5 ,'UP','DOWN'),'NOT'))
  diff$label=""
  diff$label[diff$gene %in% c("S100a8","Ccr2")]=diff$gene[diff$gene %in% c("S100a8","Ccr2")]


  ggplot(diff,aes(x = avg_log2FC,y = -log10(p_val_adj))) +
    geom_point(data = diff %>% filter(change == 'NOT' ),
               size = 2.5, color = 'grey',alpha = .9) +
    geom_point(data = diff %>% filter(change != 'NOT' ),
               mapping = aes(color=change),size =2,alpha = .9) +
    scale_color_manual(values = c('UP' = '#b42e44','DOWN' = '#005357'),
                       name = 'change'
    ) +
    geom_point(data = diff %>% filter(label!= ''),shape=21,
               mapping = aes(fill=change),size = 3.5,alpha = 1,color="black") +
    scale_fill_manual(values = c('UP' = '#fd5d6e','DOWN' = '#6dc2a5'),
                      name = 'change'
    ) +
    ggrepel::geom_text_repel(data=diff %>% filter(label!= '' ),
                             aes(x = avg_log2FC,y = -log10(p_val_adj),label=label),
                             color="black",max.overlaps = Inf,size=3,fontface="bold",
                             nudge_x = 3-diff %>% filter(label!= '' ) %>% pull(avg_log2FC),
                             nudge_y = 0.5,direction = "y",
                             point.padding = NA,
                             arrow = arrow(length = unit(0.01,"npc"),ends = "last",type = "open"),
                             segment.size=1,
                             segment.alpha=0.8,
                             segment.color="grey50"
    ) +
    guides(fill="none",
           color=guide_legend(title="Change"))+
    scale_x_continuous(limits = c(-3,4)) +
    geom_hline(yintercept = c(-log10(0.05)),
               size = 0.9,
               color = 'BLACK',
               lty = 'dashed') +
    geom_vline(xintercept = c(-log2(1.5),log2(1.5)),
               size = 0.9,
               color = 'BLACK',
               lty = 'dashed') +
    theme_classic(base_size = 18) +
    theme(panel.grid = element_blank(),
          axis.title.x = element_text(size =11),
          axis.text.x = element_text(size = 10),
          axis.title.y = element_text(size =11),
          axis.text.y  = element_text(size = 10),
          legend.text = element_text(size = 10),
          legend.title = element_text(size = 10),
          legend.position = "top") +
    xlab(bquote(Log[2] ~ '(fold change)')) +
    ylab(bquote(-Log[10] ~ italic('adj.Pvalue')))-> p
}



if(T){
  p=ggsurvplot(survival.km, data = cut.da,
               surv.median.line = "hv",  # 增加中位生存时间
               pval = TRUE,
               conf.int=TRUE,
               pval.size=5,
               ggtheme=theme_bw(base_line_size = 1)+
                 theme(axis.title = element_text(size =14,colour = "black"),
                       axis.text = element_text(size = 12,colour = "black"),
                       legend.text = element_text(size=12,colour = "black"),
                       legend.title = element_text(size=14,colour = "black")),
               xlab="Days",
               linetype = 1,
               palette=c("#36A2E0", "#E7B800"),
               legend.labs=c("High Risk", "Low Risk"))
}



if(T){
  nom_sur <- nomogram(cox,fun=canshu$fun.list,
                      lp= F,
                      funlabel=canshu$label.c,
                      maxscale=100,
                      fun.at=c('0.9','0.7','0.5','0.3','0.1'))
  pdf(file.path(paste0(current_i,"_",survival_time_id,"_nomogram.pdf")),
      height = (6.5/7)*(5+condition),width = 8)
  plot(nom_sur,xfrac=0.25)
  dev.off()
}




if(T){
  x=paste0('Nomogram-Predicted Probability of ',year,'-year')
  y=paste0(year,'-year survival probability')
  pdf(file.path(paste0(current_i,"_",year,"_year.",survival_time_id,".calibration.curve.pdf")),height = 5,width = 6)
  plot(cal_train1,lwd=2,lty=2,
       errbar.col=c(rgb(0,118,192,maxColorValue = 255)),
       xlab=x,#x轴名称
       ylab=y,#y轴名称
       col=c(rgb(192,98,83,maxColorValue = 255)))
  abline(a = 0, b = 1, col = "grey80", lwd = 2)
  lines(cal_train1[,c('mean.predicted',"KM")],lwd = 2, col = c("#eb4d4b"), pch = 16)
  dev.off()
}



if(T){
  p_forest=ggforest(model = multicox,data = cox.df,
                    fontsize=0.7,noDigits=2,main = current_i)
  ggsave(file.path(paste0(current_i,"_",survival_time_id,"_forest.pdf")),
         width = 6,height = (dim(cox.df)[2]-2)*0.85,plot = p_forest)
}




if(T){
  FeaturePlot(mon,features = name,
              reduction = "umap",pt.size = 0.0001,max.cutoff = 1.5) +
    viridis::scale_color_viridis(name = "durg2cell",
                                 labels = c(0, 1.5), limits = c(0, 1.5), breaks = c(0,1.5), na.value = "white") -> p1
  color.df=c("Mon_State1"="#64abc0", "Mon_State2"="#fab37f", "Mon_State3"="#e98741", "Mon_State4"="#82c785")
  plot_data %>% filter(drug==name) %>%
    ggplot(aes(x=value,col=predicted.id,fill=predicted.id))+
    geom_density(col=NA,size=1)+
    scale_color_manual(values = color.df) +
    scale_fill_manual(values = color.df) +
    scale_x_continuous(expand = c(0,0)) +
    labs(y="Density")+
    theme_bw() +
    theme(plot.title = element_text(hjust = 0.5),
          axis.title.x = element_text(colour = "black",size = 12),
          axis.title.y = element_text(colour = "black",size = 12),
          axis.text.x = element_text(colour = "black",size = 10),
          axis.text.y = element_text(colour = "black",size = 10),
          panel.border = element_blank(),
          panel.grid = element_blank(),
          # legend.position = "None",
          axis.line = element_line(size=1,colour = 'black')) +
    facet_wrap(~predicted.id,nrow = 4,scales = 'free_y')+
    geom_line(stat='density')+
    theme(strip.background = element_rect(fill = NA,size = 0.5),
          strip.text = element_blank()) -> p2
  ggsave(plot = p1,filename = file.path(paste0(state,"-",name,"-umap.pdf")),
         width = 4.5,height = 3.7)
  ggsave(plot = p2,filename = file.path(paste0(state,"-",name,"-density.pdf")),
         width = 3,height = 3.7)
}
