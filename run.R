# Run from the project root. The default example only needs base R.
args <- commandArgs(TRUE)
step <- if(length(args)) args[1] else "example"
stopifnot(step %in% c("example","figures","tables","all"))
dir.create("results",showWarnings=FALSE)
run <- function(file,params=character()) {
  code <- system2(file.path(R.home("bin"),"Rscript"),c("--vanilla",paste0("scripts/",file,".R"),shQuote(params)))
  if(code!=0L) stop(file," failed.")
}
if(step %in% c("example","all")) run("example")
if(step %in% c("tables","all")){
  if(length(args)<2) stop("Supply the folder holding Supplementary Tables S6 to S10.")
  run("tables",args[2])
}
if(step %in% c("figures","all")){run("fig12");run("fig6")}
message("Completed ",step,". See results/.")
