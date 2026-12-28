print(R.version.string)
for(pkg in c("readxl","ggplot2","reshape2","RColorBrewer","gplots","fields","igraph","mgcv","SeuratObject")){
  cat(pkg,if(requireNamespace(pkg,quietly=TRUE)) as.character(packageVersion(pkg)) else "not installed","\n")
}
