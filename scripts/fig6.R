library(ggplot2)
library(igraph)
dir.create("results",showWarnings=FALSE)
edges<-read.csv("inputs/pancreas_edges.csv")
anchors<-c("RPL11","RPS14","GRN","SPINT2")
stopifnot(all(anchors %in% union(edges$source,edges$target)))
colors<-setNames(c("#257E99","#D45D46","#659942","#8052A1"),sort(unique(edges$cellType)))
set.seed(17)
net<-graph_from_data_frame(edges,directed=FALSE)
coords<-layout_with_fr(net,niter=500)
pdf("results/fig6_network.pdf",width=11,height=10)
plot(net,layout=coords,vertex.size=ifelse(V(net)$name %in% anchors,5,1.6),
 vertex.color="#29445B",vertex.frame.color=NA,
 vertex.label=ifelse(V(net)$name %in% anchors,V(net)$name,NA),
 vertex.label.dist=1,vertex.label.color="black",vertex.label.family="sans",
 edge.color=adjustcolor(colors[edges$cellType],alpha.f=.26),edge.width=.6)
legend("topleft",names(colors),col=colors,lwd=3,bty="n")
dev.off()
for(g in anchors){
 d<-readRDS(paste0("inputs/",g,".rds"))
 # Within each cell population, cells were ranked by expression of the anchor.
 # Curves pool expression values for genes assigned to each source gene set.
 small<-min(table(unique(d[c("cellType","geneSet_cellType","cell_ID")])[1:2]))<10
 p<-ggplot(d,aes(cell_ID,exp,colour=geneSet_cellType,fill=geneSet_cellType))+
    facet_wrap(~cellType,nrow=1,scales="free")+
    scale_colour_manual(values=colors)+scale_fill_manual(values=colors)+
    labs(x=paste("Cell rank by",g,"expression"),y="Expression",colour="Gene set",fill="Gene set")+
    theme_classic()+theme(legend.position="bottom")
 if(small) p<-p+geom_smooth(method="loess",span=.6,alpha=.2)
 else p<-p+geom_smooth(span=.4,alpha=.2)
 ggsave(paste0("results/fig6_",g,".pdf"),p,width=15,height=4.5)
}
