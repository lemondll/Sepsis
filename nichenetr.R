library(nichenetr) # Please update to v2.0.4
library(Seurat)
library(SeuratObject)
library(tidyverse)

organism <- "mouse"


## 读取配体受体网络
if(organism == "human"){
  lr_network <- readRDS("NicheNet/lr_network_human_21122021.rds")
  ligand_target_matrix <- readRDS("NicheNet/ligand_target_matrix_nsga2r_final.rds")
  weighted_networks <- readRDS("NicheNet/weighted_networks_nsga2r_final.rds")
} else if(organism == "mouse"){
  lr_network <- readRDS("NicheNet/lr_network_mouse_21122021.rds")
  ligand_target_matrix <- readRDS("NicheNet/ligand_target_matrix_nsga2r_final_mouse.rds")
  weighted_networks <- readRDS("NicheNet/weighted_networks_nsga2r_final_mouse.rds")

}
lr_network <- lr_network %>% distinct(from, to)


seuratObj <- import("mac-harmony.rds")
seuratObj <- SeuratObject::UpdateSeuratObject(seuratObj)
seuratObj <- alias_to_symbol_seurat(seuratObj, "mouse")

nichenet_output <- nichenet_seuratobj_aggregate(
  seurat_obj = seuratObj,
  sender = "State 3",
  receiver = "State 2",
  condition_colname = "sample",
  condition_oi = "clp48h",
  condition_reference = "sham",
  expression_pct = 0.05,
  lfc_cutoff = 0.5,
  geneset = "up",
  ligand_target_matrix = ligand_target_matrix,
  lr_network = lr_network,
  weighted_networks = weighted_networks
)
save(nichenet_output,file = "mac_sender-state3_receiver-state2.rds")


nichenet_output$ligand_target_heatmap +
  scale_fill_gradient2(low = "whitesmoke",high = "royalblue") +
  xlab("Predicted target genes in Mac State 2") + ylab("Prioritized Mac State 3 cell ligands")


# 原函数可视化代码
vis_ligand_receptor_network %>%
  t() %>% make_heatmap_ggplot("Ligands", "Receptors",
                              color = "mediumvioletred", x_axis_position = "top",
                              legend_title = "Prior interaction potential")

# 重新可视化
nichenet_output$ligand_receptor_heatmap+
  theme(axis.text= element_text(colour = "black",size = 10),
        axis.title = element_text(colour = "black",size = 12)) -> p
ggsave(plot = p,filename = "mac_sender-state3_receiver-state2.pdf",
       width = 9,height = 6)
