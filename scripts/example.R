# One tissue, six genes, the same comparison and binning rules as the TSC scripts.
dir.create("results",showWarnings=FALSE)
x <- read.delim("inputs/bladder.tsv")
stopifnot(nrow(x)==12441,sum(x$group=="Old")==7473,sum(x$group=="Young")==4968)
genes <- sub("^count_","",grep("^count_",names(x),value=TRUE))
values <- function(g) {
  y <- x[[paste0("expr_",g)]]
  y[x[[paste0("count_",g)]]<=10 | y<=0] <- NA_real_
  y
}
test <- function(g) {
  v <- values(g)
  young <- v[!is.na(v)&x$group=="Young"]
  old <- v[!is.na(v)&x$group=="Old"]
  ok <- length(young)>1 && length(old)>1 && sd(young)>0 && sd(old)>0
  data.frame(gene=g,young=length(young),old=length(old),
    log2FC=if(ok) log2(mean(old)/mean(young)) else NA,
    p=if(ok) t.test(young,old)$p.value else NA,
    p_old_greater=if(ok) t.test(young,old,alternative="less")$p.value else NA)
}
stats <- do.call(rbind,lapply(genes,test))
write.csv(stats,"results/bladder_genes.csv",row.names=FALSE)
# Historical pre-screen for pair calculation. It is not the downstream reporting filter.
use <- with(stats,gene[!is.na(p)&p<0.2&young>=50&old>=50])
pair <- function(g,h) {
  a <- values(g); b <- values(h)
  i <- which(is.finite(a)&is.finite(b))
  i <- i[order(a[i],b[i],x$group[i]=="Old")]
  bin <- ceiling(seq_along(i)/10)
  block <- function(y) as.vector(tapply(y[i],bin,mean))
  data.frame(anchor=g,partner=h,n=length(i),old=sum(x$group[i]=="Old"),
    pearson=cor(a[i],b[i]),bin_mean_pearson=cor(block(a),block(b)))
}
stopifnot(all(c("MTATP6P1","IL1B") %in% use))
z <- pair("MTATP6P1","IL1B")
print(stats);print(z)
write.csv(z,"results/bladder_pair.csv",row.names=FALSE)
# Supplementary Table S4, pair sheet, TSC / Bladder / MTATP6P1 / IL1B.
stopifnot(z$n==376,z$old==85,abs(z$pearson-0.38679261)<1e-6,
          abs(z$bin_mean_pearson-0.711725)<1e-6)
