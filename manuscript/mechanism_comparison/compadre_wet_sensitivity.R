# Run locally with an authorized full COMPADRE RData file. Do not redistribute matrices.
library(Rcompadre)
args <- commandArgs(TRUE)
stopifnot(length(args)==2, file.exists(args[1]))
x <- cdb_fetch(args[1])
d <- as.data.frame(x@data)
required <- c("SpeciesAccepted","MatrixSplit","MatrixTreatment","MatrixCaptivity","ProjectionInterval","MatrixComposite")
stopifnot(all(required %in% names(d)))
print(lapply(d[required[-1]], table, useNA="ifany"))
wet <- read.csv(args[2], stringsAsFactors=FALSE)
names(wet)[names(wet)=="accepted"] <- "SpeciesAccepted"
wet <- subset(wet, indicator>7 & !is.na(SpeciesAccepted) & SpeciesAccepted!="")
# Exact names only; ambiguous joins excluded, never impute from genus.
wet <- wet[!duplicated(wet$SpeciesAccepted) & !duplicated(wet$SpeciesAccepted,fromLast=TRUE),]
A <- matA(x); U <- matU(x); F <- matF(x); C <- matC(x)
rho <- function(m) max(Mod(eigen(m,only.values=TRUE)$values))
predict_one <- function(i,q){
  a <- A[[i]]; u <- U[[i]]; f <- F[[i]]; c <- C[[i]]
  if(any(!is.finite(c(a,u,f,c))) || any(c(a,u,f,c)<0)) return(NULL)
  if(max(abs(a-u-f-c))>1e-7 || any(colSums(u)>1+1e-7)) return(NULL)
  e <- eigen(a); lam <- rho(a)
  if(lam<=0 || sum(abs(Mod(e$values)-lam)<1e-8)!=1) return(NULL)
  j <- which.min(abs(e$values-lam))
  v <- Re(e$vectors[,j]); v <- v*sign(sum(v))
  if(any(v<=0)) return(NULL)
  v <- v/sum(v)
  matrices <- list(sexual=a-q*f, clonal=a-q*c, all_U=a-q*u)
  # All U includes dormant stages and growth: not adult survival alone.
  out <- lapply(names(matrices), function(k){
    m <- matrices[[k]]; p <- v; base <- v; rows <- list()
    for(t in 1:20){
      p <- drop(m%*%p); base <- drop(a%*%base)
      if(t %in% c(1,3,5,10,20)) rows[[length(rows)+1]] <- data.frame(
        row=i, species=d$SpeciesAccepted[i], q=q, mechanism=k, year=t,
        log_ratio=log(sum(p)/sum(base)), lambda=lam,
        elasticity_proxy=(log(lam)-log(rho(m)))/(-log(1-q)))
    }
    do.call(rbind,rows)
  })
  do.call(rbind,out)
}
# Explicit annual, wild, unmanipulated, divided and individual matrices only.
idx <- which(d$SpeciesAccepted %in% wet$SpeciesAccepted &
             d$MatrixSplit=="Divided" & d$MatrixTreatment=="Unmanipulated" &
             d$MatrixCaptivity=="W" & suppressWarnings(as.numeric(as.character(d$ProjectionInterval)))==1 &
             d$MatrixComposite=="Individual")
cat("exact matched taxa",length(intersect(d$SpeciesAccepted,wet$SpeciesAccepted)),
    "eligible matrices",length(idx),"\n")
rows <- lapply(idx,function(i) do.call(rbind,lapply(c(.05,.13,.30),function(q) predict_one(i,q))))
res <- do.call(rbind,rows)
if(is.null(res) || !nrow(res)) stop("No eligible matrices; review printed metadata levels without relaxing gates automatically")
# Source-study weighting: equal matrices within study then equal studies within species.
stopifnot(all(c("Authors","YearPublication") %in% names(d)))
res$study <- paste(d$Authors[res$row],d$YearPublication[res$row],sep=":")
stopifnot(!anyNA(d$Authors[res$row]),!anyNA(d$YearPublication[res$row]))
st <- aggregate(cbind(log_ratio,elasticity_proxy)~species+study+q+mechanism+year,res,median)
sp <- aggregate(cbind(log_ratio,elasticity_proxy)~species+q+mechanism+year,st,mean)
summary <- aggregate(log_ratio~q+mechanism+year,sp,function(v)c(n=length(v),median=median(v),lo=quantile(v,.25),hi=quantile(v,.75)))
print(summary)
# Keep species-derived values local pending data-use review.
write.csv(sp,"compadre_species_local.csv",row.names=FALSE)
write.csv(summary,"compadre_wet_summary.csv",row.names=FALSE)
capture.output(x@version,file="compadre_version.txt")
