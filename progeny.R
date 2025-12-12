data=import("D:\\DLL\\My.Sepsis\\0.Mm_data\\mouse-clp-bulk\\gene_expression_anno.xls")
data=select(data,c("gene_id","gene_name","CLP24h-1_count","CLP24h-2_count","CLP24h-3_count","CLP24h-4_count",
                   "CLP24h-5_count","CLP24h-6_count",
                   "CLP6h-1_count","CLP6h-2_count","CLP6h-3_count","CLP6h-4_count","CLP6h-5_count","CLP6h-6_count","CSham-1_count",
                   "CSham-2_count","CSham-3_count","CSham-4_count","CSham-5_count","CSham-6_count",
                   "CLP24h-1_FPKM","CLP24h-2_FPKM","CLP24h-3_FPKM","CLP24h-4_FPKM","CLP24h-5_FPKM","CLP24h-6_FPKM",
                   "CLP6h-1_FPKM","CLP6h-2_FPKM","CLP6h-3_FPKM","CLP6h-4_FPKM","CLP6h-5_FPKM","CLP6h-6_FPKM","CSham-1_FPKM",
                   "CSham-2_FPKM","CSham-3_FPKM","CSham-4_FPKM","CSham-5_FPKM","CSham-6_FPKM"))
data=select(data,-gene_id) %>%
  aggregate(.~gene_name,mean,data=.) %>%
  tibble::column_to_rownames("gene_name")
data1=select(data,c(grep("Sham...count",colnames(data),value = T),grep("CLP24h...count",colnames(data),value = T)))
data2=select(data,c(grep("Sham...FPKM",colnames(data),value = T),grep("CLP24h...FPKM",colnames(data),value = T)))
source("D:\\DLL\\Rpackages\\Lemondll\\R\\Run_experiment_pathway_activate.R")

Run_experiment_pathway_activate(gene_expression=data1,
                                species="Mouse",  # "Mouse"
                                model_top=100,
                                pathway_top=100,
                                output="14种通路活性分析/bulk_count/",
                                data_type="bulk",
                                sample=c(rep(TRUE,6),rep(FALSE,6))) -> pathway
export(pathway %>% as.data.frame() %>% tibble::rownames_to_column("id"),
       file.path("14种通路活性分析/bulk_count/","pathway_score.xlsx"))
pathway=import(file.path("14种通路活性分析/bulk_count/","pathway_score.xlsx"))
pathway %>% filter(id=="TNFa") %>% as.data.frame() %>% tibble::column_to_rownames("id") %>% t() %>%
  as.data.frame() %>% tibble::rownames_to_column("id") %>%
  tidyr::separate(col = "id",into=c("group","sample"),sep = "-") -> plot_da
plot_da$group[plot_da$group=="CSham"]="Sham"
plot_da$group[plot_da$group=="CLP24h"]="Clp24h"
plot_da$group=factor(plot_da$group,levels = c("Sham","Clp24h"))
set.seed(20250220)
ggplot(data = plot_da, aes(x = group, y = TNFa, fill = group)) +
  geom_jitter(shape = 21, size = 6, alpha = 1, stroke = 0.1,color="#FFFFFF",
              position = position_jitterdodge(jitter.width = 0.3, dodge.width = 0.7)) +
  stat_boxplot(geom = "errorbar", width = 0.15, size = 0.2, position = position_dodge(width = 0.7)) +
  scale_fill_manual(values = c("#377EB8","#E41A1C")) +
  theme_bw() +
  labs(x = "", y = "The Pathway activation score",fill="Group")+
  theme(axis.title.x = element_text(size = 14),
        axis.title.y = element_text(size = 14),
        axis.text.x = element_text(size = 12,colour = "black"),
        axis.text.y = element_text(size = 12,colour = "black"),
        strip.text = element_text(size = 14),
        legend.position = "top", # 设置图例位置
        legend.title = element_text(size = 14),
        legend.text = element_text(size = 12))+
  stat_compare_means(
    comparisons = list(c("Sham","Clp24h")),
    method = "t.test",
    label = "p.signif",
    step.increase = 0.2,
    tip.length = 0.01
  ) -> pw
ggsave(plot = pw,filename ="14种通路活性分析/bulk_count/TNFa-通路激活得分.pdf" ,width = 3,height = 4.3)
