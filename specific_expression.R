if(T){
  diff_markers=list()
  for (i in c("State 1","State 2","State 3","State 4")){
    for(j in c("clp24h","clp48h","clp6h")){
      set.seed(20201111)
      message(paste0(format(Sys.time(), "%Y-%m-%d %H:%M:%S"),"\tworking with ",i," ",j,"_Vs_sham"))

      tmp1 <- colnames(Sobj)[which(Sobj$state ==i & Sobj$sample=="sham")]
      tmp2 <- colnames(Sobj)[which(Sobj$state ==i & Sobj$sample==j)]

      if(length(tmp1)==1 | length(tmp2)==1) next

      if(length(tmp1)>1000){cells1<-sample(tmp1,1000)}else{cells1<-tmp1}
      if(length(tmp2)>1000){cells2<-sample(tmp2,1000)}else{cells2<-tmp2}

      markers <- FindMarkers(subset(Sobj,cells=c(cells1,cells2)), ident.1 = {j},
                             ident.2 = "sham",group.by = "sample",
                             min.pct = 0.1,logfc.threshold=0)
      markers <- tibble::rownames_to_column(markers,"gene") |> filter(p_val_adj<0.05)
      markers <- mutate(markers,type=paste0(i,"-",j,"_Vs_sham"))

      diff_markers[[length(diff_markers)+1]] <- markers
    }
  }
  do.call(rbind,diff_markers) %>% export(.,file.path(output,"sample_SS_Vs_HE.diffgene.xlsx"))
}
