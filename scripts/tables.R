# Analytical checks from deposited tables. Keep the two S10 testing families separate.
library(readxl)
folder <- commandArgs(TRUE)[1]
dir.create("results",showWarnings=FALSE)
sheet <- function(i,k=1){
  path <- list.files(folder,paste0("^Supplementary Table S",i,"[.].*xlsx$"),full.names=TRUE)
  stopifnot(length(path)==1)
  types <- if(i==10) c("text","numeric","numeric",rep("text",5),rep("numeric",10)) else "text"
  tab <- as.data.frame(read_excel(path,sheet=k,col_types=types,.name_repair="unique_quiet"))
  if(i!=10) for(j in if(i %in% c(6,8)) 5:6 else 3:4) tab[[j]] <- as.numeric(tab[[j]])
  tab
}
for(i in c(6,8)){
  x <- sheet(i); context <- x[[if(i==6) 3 else 4]]
  m <- table(x[[1]],context)>0
  both <- crossprod(1*m)
  j <- both/(outer(diag(both),diag(both),"+")-both)
  tag <- paste0("results/fig",i/2)
  write.csv(j,paste0(tag,"_jaccard.csv"))
  write.csv(data.frame(gene=rownames(m),contexts=rowSums(m)),paste0(tag,"_recurrence.csv"),row.names=FALSE)
  stopifnot(all(diag(j)==1),isSymmetric(j))
  pdf(paste0(tag,"_check.pdf"),width=12,height=11)
  tree <- as.dendrogram(hclust(as.dist(1-j),method="ward.D2"))
  heatmap(j,Rowv=tree,Colv="Rowv",scale="none",margins=c(16,16),col=hcl.colors(100,"YlOrRd",rev=TRUE),main="Jaccard similarity")
  # Counts of distinct contexts, with the strict cutoffs used in main.R.
  freq <- rowMeans(m)
  class <- ifelse(freq>.6,"Global",ifelse(freq<.1,"Specific","Intermediate"))
  avg <- aggregate(x[[5]],list(gene=x[[1]],context=context),mean)
  avg$class <- class[match(avg$gene,rownames(m))]
  write.csv(avg,paste0(tag,"_by_context.csv"),row.names=FALSE)
  rank <- sort(tapply(avg$x,avg$gene,mean),decreasing=TRUE)
  selected <- unlist(lapply(c("Global","Specific"),function(k)
    head(names(rank)[names(rank) %in% rownames(m)[class==k]],10)))
  sub <- avg[avg$gene %in% selected,]
  print(ggplot2::ggplot(sub,ggplot2::aes(context,gene,colour=x))+
    ggplot2::geom_point(size=3)+ggplot2::facet_grid(class~.,scales="free_y")+
    ggplot2::scale_colour_viridis_c()+ggplot2::theme_bw()+
    ggplot2::theme(axis.text.x=ggplot2::element_text(angle=90,hjust=1))+
    ggplot2::labs(colour="Mean log2FC",x=NULL,y=NULL))
  go <- sheet(i+1)
  stopifnot(all(go[[4]]>=0,na.rm=TRUE))
  message("S",i+1,": column 4 range ",paste(range(go[[4]],na.rm=TRUE),collapse=" to "))
  # Preserve table values as provided. Do not transform the adjusted column a second time.
  write.csv(go[order(go[[10]],go[[3]]),],paste0(tag,"_GO.csv"),row.names=FALSE)
  # Archived gsea.R uses this score directly and ranks larger scores first.
  for(organ in sort(unique(go[[10]]))){
    z <- go[go[[10]]==organ,]
    z <- head(z[order(z[[4]],decreasing=TRUE),],10)
    par(mar=c(5,30,4,2))
    barplot(rev(z[[4]]),names.arg=substr(rev(z[[1]]),1,74),las=1,cex.names=.7,
            horiz=TRUE,main=organ,xlab="-log10(adjusted P)",col="#287B83",border=NA)
  }
  dev.off()
}
for(k in 1:2){
  t <- sheet(10,k)
  stopifnot(nrow(t)==c(3600,21150)[k],all(as.matrix(t[9:12])>=0))
  a<-t[[9]]; b<-t[[10]]; c0<-t[[11]]; d<-t[[12]]
  p <- phyper(a-1,a+b,c0+d,a+c0,lower.tail=FALSE)
  q <- p.adjust(p,"bonferroni")
  same <- function(u,v) abs(u-v)<=1e-6*pmax(abs(u),abs(v),1e-300)
  ok <- same(p,t$p_greater)&same(q,t$q_greater)
  message("S10 sheet ",k,": ",sum(ok),"/",length(ok)," matching one-sided tests")
  write.csv(cbind(t,check_p=p,check_q=q,match=ok),paste0("results/S10_",k,".csv"),row.names=FALSE)
  # Descriptive view of the fixed setting discussed in the paper.
  view <- t[t[[2]]==700 & t[[3]]==0,]
  view$context <- paste(view[[5]],view[[6]],if(k==2) view[[8]] else "")
  view$score <- -log10(pmax(view$q_greater,1e-300))
  pdf(paste0("results/fig5_check_",k,".pdf"),width=12,height=10)
  for(chunk in split(unique(view$context),ceiling(seq_along(unique(view$context))/30))){
    print(ggplot2::ggplot(view[view$context %in% chunk,],ggplot2::aes(Geneset,context,fill=score))+
      ggplot2::geom_tile(colour="white")+ggplot2::scale_fill_viridis_c()+
      ggplot2::theme_bw()+ggplot2::labs(y=NULL,x=NULL,fill="-log10(q)",title="STRING 700, no expansion"))
  }
  dev.off()
  if(k==2){
    hit <- which(t[[2]]==700 & t[[3]]==0 & grepl("^James",t[[5]]) & t[[6]]=="Colon" & q<0.05 & grepl("Nk Cell|Cd8[+] T Cell|B Cell$",t[[8]]))
    print(t[hit,c(1,8,17)])
    stopifnot(length(hit)==3,all(signif(sort(q[hit]),3)==c(9.29e-9,1.63e-4,2.19e-4)))
  }
  stopifnot(all(ok))
}
