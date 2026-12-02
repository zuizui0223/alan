# Extend the verified 42-matrix COMPADRE release panel without changing eligibility.
# Rscript compadre_stage_extension.R release.RData matrix_screen.csv output_dir [adjudicated_stages.csv]
# First run emits stage_inventory.csv for manual review. Do not guess flowering stage from order.
args <- commandArgs(TRUE)
stopifnot(length(args) %in% c(3,4), unname(tools::md5sum(args[1])) == "322b9f540cc768542ab9567c8429fccf")
env <- new.env(parent=emptyenv())
stopifnot(identical(load(args[1], envir=env), "compadre"))
release <- env$compadre
d <- release$metadata
stopifnot(identical(as.character(release$version$Version),"6.26.3.0"), nrow(d)==9178)
ledger <- subset(read.csv(args[2],check.names=FALSE), status=="estimated")
stopifnot(nrow(ledger)==42, length(unique(ledger$species))==8, !anyDuplicated(ledger$matrix_id))
ix <- match(ledger$matrix_id,d$MatrixID)
stopifnot(!anyNA(ix), all(ledger$species==d$SpeciesAccepted[ix]))
out <- args[3]
dir.create(out,recursive=TRUE,showWarnings=FALSE)
inv <- do.call(rbind,lapply(ix,function(i) {
    s <- release$matrixClass[[i]]
    stopifnot(all(s$MatrixID==d$MatrixID[i]), identical(as.integer(s$MatrixClassNumber),seq_len(nrow(s))))
    s
}))
write.csv(inv,file.path(out,"stage_inventory.csv"),row.names=FALSE)
review <- NULL
if(length(args)==4){
    review <- read.csv(args[4],stringsAsFactors=FALSE)
    stopifnot(all(c("matrix_id","stage_number","flowering","source") %in% names(review)),
              !anyDuplicated(review[c("matrix_id","stage_number")]),
              all(review$flowering %in% c(0,1)), all(nzchar(review$source)),
              !anyNA(review$source))
}
times <- c(1,3,5,10,20)
run <- function(j) {
    i <- ix[j]
    mat <- release$mat[[i]]
    s <- release$matrixClass[[i]]
    A <- mat$matA; U <- mat$matU; F <- mat$matF; C <- mat$matC
    stopifnot(all(is.finite(c(A,U,F,C))),min(A,U,F,C)>=0,
              max(abs(A-U-F-C))<=1e-7,max(colSums(U))<=1+1e-7)
    active <- s$MatrixClassOrganized=="active"
    prop <- s$MatrixClassOrganized=="prop"
    dorm <- s$MatrixClassOrganized=="dorm"
    eig <- eigen(A)
    lam <- max(Mod(eig$values))
    v <- Re(eig$vectors[,which.min(Mod(eig$values-lam))])
    v <- v*sign(sum(v));v <- v/sum(v)
    stopifnot(lam>0,sum(abs(Mod(eig$values)-lam)<1e-8)==1,all(v>1e-12),max(abs(A%*%v-lam*v))<1e-7)
    flower <- NULL
    if(!is.null(review)){
        m <- subset(review,matrix_id==ledger$matrix_id[j])
        if(nrow(m)>0){
            stopifnot(nrow(m)==length(v), setequal(m$stage_number,seq_along(v)))
            flower <- m$flowering[match(seq_along(v),m$stage_number)]==1
            stopifnot(all(!flower | active),any(flower),any(active & !flower))
        }
    }
    masks <- list(F=F, active_origin_U=U*outer(rep(1,length(v)),active),
                  propagule_exit_U=U*outer(active,prop),
                  propagule_persistence_U=U*outer(prop,prop))
    if(!is.null(flower)) masks$flowering_origin_U <- U*outer(rep(1,length(v)),flower)
    trajectory <- function(k,q){
        B <- A-q*masks[[k]]
        stopifnot(min(B)>=0)
        a <- z <- v; result <- list()
        for(t in seq_len(20)){
            a <- drop(A%*%a);z <- drop(B%*%z)
            if(t %in% times){
                stopifnot(sum(a[active])>0,sum(a)>0)
                result[[length(result)+1]] <- data.frame(year=t,
                   active_ratio=sum(z[active])/sum(a[active]), total_ratio=sum(z)/sum(a),
                   active_fraction=sum(z[active])/sum(z),
                   active_fraction_base=sum(a[active])/sum(a),
                   flower_fraction=if(is.null(flower) || sum(z[active])==0) NA_real_ else sum(z[flower])/sum(z[active]),
                   flower_fraction_base=if(is.null(flower)) NA_real_ else sum(a[flower])/sum(a[active]))
            }
        }
        do.call(rbind,result)
    }
    f <- trajectory("F",.13)
    target <- f$active_ratio[f$year==10]
    stopifnot(abs(log(target)-ledger$active_log_ratio[j])<1e-7,
              abs(log(f$total_ratio[f$year==10])-ledger$total_log_ratio[j])<1e-7)
    rows <- list()
    save <- function(k,scenario,q,z) {
        rows[[length(rows)+1]] <<- cbind(matrix_id=ledger$matrix_id[j],
           species=ledger$species[j],population=ledger$population[j],study=ledger$study[j],
           process=k,scenario=scenario,q=q,z)
    }
    for(k in names(masks)){
        if(!any(masks[[k]]>0)) next
        save(k,"fixed_13pct",.13,trajectory(k,.13))
        if(k=="F") next
        z <- trajectory(k,1)
        if(z$active_ratio[z$year==10]>target+1e-10) next
        lo <- 0;hi <- 1
        for(iter in seq_len(60)){
            q <- (lo+hi)/2;z <- trajectory(k,q)
            if(z$active_ratio[z$year==10]>target) lo <- q else hi <- q
        }
        q <- (lo+hi)/2;z <- trajectory(k,q)
        stopifnot(abs(z$active_ratio[z$year==10]-target)<1e-8)
        save(k,"matched_F_10y",q,z)
    }
    do.call(rbind,rows)
}
res <- do.call(rbind,lapply(seq_len(nrow(ledger)),run))
write.csv(res,file.path(out,"stage_trajectories.csv"),row.names=FALSE)
cat("42 original F endpoint checks passed; manually reviewed flowering matrices:",
    length(unique(res$matrix_id[!is.na(res$flower_fraction_base)])),"\n")
