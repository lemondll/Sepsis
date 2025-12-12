ps=function(filename,plot=FALSE,w=12,h=6){
  if (is.object(plot)) {print(plot)}
  plot <- recordPlot()
  pdf(file = filename, onefile = T, width = w, height = h)
  replayPlot(plot)
  dev.off()
}

# 参数
seuratdata="Mac-11_sham-clp6-48.rds"
celltype="state"
species="mouse"
group="sample"
cellchatdatabase=c("Secreted Signaling","Cell-Cell Contact")
output="通讯改变"
ppi=TRUE

# 读取数据
da=import(seuratdata)
da@meta.data$celltype_CellChat=da@meta.data[,celltype]
da@meta.data$group_CellChat=da@meta.data[,group]
Idents(da)="celltype_CellChat"

# 分析
for(group in unique(da$group_CellChat)){
  ppi=TRUE
  da_group=subset(da,group_CellChat==group)
  cellchat=createCellChat(object = da_group,group.by = "celltype_CellChat")
  if(species=="mouse"){cellchatdb=CellChatDB.mouse}else if(species=="human"){cellchatdb=CellChatDB.human}else{stop("species is mouse or human...")}
  cellchatdb.use=subsetDB(cellchatdb,search=cellchatdatabase)
  cellchat@DB=cellchatdb.use
  cellchat=subsetData(cellchat)
  cellchat=identifyOverExpressedGenes(cellchat)
  cellchat=identifyOverExpressedInteractions(cellchat)
  if(ppi & species=="mouse"){cellchat=projectData(cellchat,PPI.mouse);rawuse=TRUE;ppi="PPI"}else if(ppi & species=="human"){
    cellchat=projectData(cellchat,PPI.human);rawuse=TRUE;ppi="PPI"
  }else{cellchat=cellchat;rawuse=FALSE;ppi="No-PPI"}
  cellchat=computeCommunProb(cellchat,raw.use = rawuse,population.size = T)
  cellchat=filterCommunication(cellchat,min.cells = 10)
  df.net=subsetCommunication(cellchat)
  export(df.net,file.path(output,paste0(group,"_",species,"_",ppi,"_","net_lr.csv")))
  cellchat=computeCommunProbPathway(cellchat)
  df.netp=subsetCommunication(cellchat,slot.name = "netP")
  export(df.netp,file.path(output,paste0(group,"_",species,"_",ppi,"_","df.netp.csv")))
  cellchat=aggregateNet(cellchat)
  cellchat=netAnalysis_computeCentrality(cellchat,slot.name = "netP")
  export(cellchat,file.path(output,paste0(group,"_",species,"_",ppi,"_","cellchat.rds")))
}

zuhe=data.frame(experimental=c("clp6h","clp24h","clp48h"),control=c("sham","sham","sham"))
for(i in 1:dim(zuhe)[1]){
  name=paste0(zuhe$control[i],"_VS_",zuhe$experimental[i])
  print(name)
  dir.create(file.path(output,name))
  output_i=file.path(output,name)
  control_cellchat=import(grep("rds$",
                               grep(zuhe$control[i],dir(full.names = T),value = T),value=T))
  experimental_cellchat=import(grep("rds$",
                                    grep(zuhe$experimental[i],dir(full.names = T),value = T),
                                    value=T))
  object.list <- list(control_group = control_cellchat,
                      experimental_group = experimental_cellchat)
  cellchat <- mergeCellChat(object.list, add.names = names(object.list))

  pos.dataset = "experimental_group"
  features.name = pos.dataset
  cellchat <- identifyOverExpressedGenes(cellchat,
                                         group.dataset = "datasets",
                                         pos.dataset = pos.dataset,
                                         features.name = features.name,
                                         only.pos = FALSE,
                                         thresh.pc = 0.1,
                                         thresh.fc = 0.05)
  net <- netMappingDEG(cellchat, features.name = features.name)
  net.up <- subsetCommunication(cellchat, net = net,
                                datasets = "experimental_group",
                                ligand.logFC = 0.1,
                                receptor.logFC = 0.1)
  net.down <- subsetCommunication(cellchat,
                                  net = net,
                                  datasets = "control_group",
                                  ligand.logFC = -0.1,
                                  receptor.logFC = -0)
  pairLR.use.up = net.up[, "interaction_name", drop = F]
  gg7 <- netVisual_bubble(cellchat,
                          pairLR.use = pairLR.use.up,
                          sources.use = c(1:length(rownames(num.link))),
                          targets.use = c(1:length(rownames(num.link))),
                          comparison = c(1, 2),
                          angle.x = 90,
                          remove.isolate = F,
                          title.name = paste0("Up-regulated signaling in ", names(object.list)[2]))
  ggsave(plot = gg7,filename = file.path(output_i,"5.up.pdf"),
         width = length(unique(gg7$data$source.target))*0.25+2,
         height = length(unique(gg7$data$interaction_name_2))*0.19+4)
}
