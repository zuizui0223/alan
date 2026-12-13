# Replay published posterior draws, not a fresh fit.
# Each of the four treatment models was fitted separately by authors.
# Independent posterior differences use random cross-arm pairing; preserve within-arm source covariance.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==2)
model <- readRDS(args[1]); out <- args[2]
dir.create(out,recursive=TRUE,showWarnings=FALSE)
stopifnot(is.list(model),length(model)==4)
families <- c("Chironomidae","Tanypodinae","Cicadellidae","Curculionidae")
arm_names <- c("Control","ALAN","Crayfish","ALAN + Crayfish")
draws <- list()
for (m in model) {
  d <- as.data.frame(m$draws)
  stopifnot(all(c("Treatment",families) %in% names(d)))
  arm <- unique(as.character(d$Treatment))
  stopifnot(length(arm)==1,arm %in% arm_names,is.null(draws[[arm]]))
  x <- as.matrix(d[,families]); storage.mode(x)<-"double"
  stopifnot(all(is.finite(x)),all(x>=0),all(x<=1),max(abs(rowSums(x)-1))<1e-5)
  draws[[arm]] <- cbind(x,Aquatic=x[,1]+x[,2],Terrestrial=x[,3]+x[,4])
}
stopifnot(setequal(names(draws),arm_names))
n <- vapply(draws,nrow,integer(1))
stopifnot(length(unique(n))==1,n[1]>100)
n <- n[1]
summ <- function(x) {
  d <- density(x)
  xs <- sort(x); k <- ceiling(0.95*length(xs))
  j <- which.min(xs[k:length(xs)]-xs[seq_len(length(xs)-k+1)])
  pg <- mean(x>0)
  c(n=length(x),mean=mean(x),median=median(x),MAP=d$x[which.max(d$y)],
    ETlow=unname(quantile(x,.025)),EThigh=unname(quantile(x,.975)),
    HDIlow=xs[j],HDIhigh=xs[j+k-1],p_positive=pg,p_negative=mean(x<0),p_abs_lt_0.05=mean(abs(x)<.05))
}
arms <- do.call(rbind,lapply(arm_names,function(a) do.call(rbind,lapply(colnames(draws[[a]]),function(k) data.frame(arm=a,source=k,t(summ(draws[[a]][,k])),check.names=FALSE)))))
# Author pairing convention (by draw index). Also independent cross-arm resampling.
calc <- function(ds) {
  C <- ds[["Control"]];L <- ds[["ALAN"]];Z <- ds[["Crayfish"]];B <- ds[["ALAN + Crayfish"]]
  list(light_no_crayfish=L-C,light_with_crayfish=B-Z,
       crayfish_no_light=Z-C,crayfish_with_light=B-L,
       combined_vs_control=B-C,light_average=(L-C+B-Z)/2,
       light_by_crayfish=(B-Z)-(L-C))
}
results <- function(ds,method) {
  cs <- calc(ds)
  do.call(rbind,lapply(names(cs),function(cn) do.call(rbind,lapply(colnames(cs[[cn]]),function(k) data.frame(method=method,contrast=cn,source=k,t(summ(cs[[cn]][,k])),check.names=FALSE)))))
}
indexed <- results(draws,"author_index")
set.seed(20261213)
# Draw independently from each of the separately fitted marginal posterior distributions.
# 100k resampled combinations stabilize Monte Carlo pairing, not effective sample size.
rs <- lapply(draws,function(x)x[sample.int(n,100000,replace=TRUE),,drop=FALSE])
resampled <- results(rs,"independent_resampling")
res <- rbind(indexed,resampled)
write.csv(arms,file.path(out,"posterior_arms.csv"),row.names=FALSE)
write.csv(res,file.path(out,"posterior_contrasts.csv"),row.names=FALSE)
# Show source audit and concise results, with CSV for exact numeric values.
cat("SOURCE_DRAWS",n,"per arm\n")
cat("ARMS_CSV_BEGIN\n");write.table(arms[arms$source %in% c("Aquatic","Terrestrial"),],sep=",",row.names=FALSE);cat("ARMS_CSV_END\n")
cat("CONTRASTS_CSV_BEGIN\n");write.table(res[res$source=="Aquatic",],sep=",",row.names=FALSE);cat("CONTRASTS_CSV_END\n")
# Keep flume replication explicit; 48 consumer measurements = 16 independent units.
cat("MODEL_REPLAY_COMPLETE\n")


# Audit the author script's marginal MAP indexing: it indexes raw samples with
# the density-grid index, unlike its correct density$x contrast calculation.
map_audit <- do.call(rbind,lapply(arm_names,function(a) {
 x <- draws[[a]][,"Aquatic"]; de <- density(x); i <- which.max(de$y)
 data.frame(arm=a,legacy_indexed_sample=x[i],density_grid_MAP=de$x[i],mean=mean(x))
}))
# For equal source-normalized total assimilated resource, terrestrial contribution
# ratio is (1-p_light)/(1-p_dark). Threshold total-assimilation ratio for greater
# terrestrial contribution is its reciprocal. This is NOT a capture/mortality ratio.
thresholds <- list(no_crayfish=rs[["Control"]][,"Terrestrial"]/rs[["ALAN"]][,"Terrestrial"],
  with_crayfish=rs[["Crayfish"]][,"Terrestrial"]/rs[["ALAN + Crayfish"]][,"Terrestrial"])
sc <- do.call(rbind,lapply(names(thresholds),function(k) {
 x <- thresholds[[k]]
 stopifnot(all(is.finite(x)),all(x>0))
 do.call(rbind,lapply(c(.5,.75,1,1.25,1.5,2),function(r) data.frame(
  stratum=k,assumed_total_assimilation_ratio=r,
  threshold_median=median(x),threshold_q025=unname(quantile(x,.025)),
  threshold_q975=unname(quantile(x,.975)),p_terrestrial_contribution_increase=mean(r>x))))
}))
write.csv(map_audit,file.path(out,"map_index_audit.csv"),row.names=FALSE)
write.csv(sc,file.path(out,"conditional_terrestrial_scenarios.csv"),row.names=FALSE)
cat("MAP_AUDIT_BEGIN\n");write.table(map_audit,sep=",",row.names=FALSE);cat("MAP_AUDIT_END\n")
cat("SCENARIOS_BEGIN\n");write.table(sc,sep=",",row.names=FALSE);cat("SCENARIOS_END\n")
