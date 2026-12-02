# Fixed 13% sexual recruitment scenario for all exact wet-roster matches.
# Usage: Rscript compadre_release_screen.R COMPADRE_v.6.26.3.0.RData species.csv out_dir
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 3)
if (.Platform$OS.type == "windows") invisible(Sys.setlocale("LC_CTYPE", ".UTF-8"))
stopifnot(unname(tools::md5sum(args[1])) == "322b9f540cc768542ab9567c8429fccf")
source_env <- new.env(parent = emptyenv())
stopifnot(identical(load(args[1], envir = source_env), "compadre"))
release <- source_env$compadre
d <- release$metadata
stopifnot(identical(as.character(release$version$Version), "6.26.3.0"),
          nrow(d) == 9178, !anyDuplicated(d$MatrixID))
wet <- read.csv(args[2], stringsAsFactors = FALSE, check.names = FALSE, fileEncoding = "UTF-8")
stopifnot(nrow(wet) == 363, !anyDuplicated(wet$sp), all(wet$indicator > 7),
          !anyNA(wet$accepted), all(wet$candidate %in% c("True", "False")))
wet$group <- ifelse(wet$candidate == "True", "candidate", "reference")
duplicate <- duplicated(wet$accepted) | duplicated(wet$accepted, fromLast = TRUE)
unique_names <- wet[!duplicate, ]
matched_indices <- which(d$SpeciesAccepted %in% unique_names$accepted)
m <- d[matched_indices, ]
group <- unique_names$group[match(m$SpeciesAccepted, unique_names$accepted)]
stopifnot(!anyNA(m$Authors), !anyNA(m$YearPublication))
study <- paste(m$Authors, m$YearPublication, sep = " | ")
# Check for merged citations with different known DOI/ISBN under this study definition.
stopifnot(all(tapply(m$DOI_ISBN, study, function(x) length(unique(na.omit(x)))) <= 1))
eligible <- with(m, MatrixComposite == "Individual" & MatrixSplit == "Divided" &
                 MatrixTreatment == "Unmanipulated" & MatrixCaptivity == "W" &
                 suppressWarnings(as.numeric(as.character(ProjectionInterval))) == 1)
eligible[is.na(eligible)] <- FALSE

project <- function(i) {
    item <- release$mat[[i]]
    stages <- release$matrixClass[[i]]
    stopifnot(item$MatrixID == d$MatrixID[i], all(stages$MatrixID == item$MatrixID))
    A <- item$matA
    U <- item$matU
    F <- item$matF
    C <- item$matC
    stopifnot(nrow(A) == ncol(A), nrow(stages) == nrow(A),
              identical(as.integer(stages$MatrixClassNumber), seq_len(nrow(A))))
    excluded <- function(reason) list(status = reason)
    if (any(!is.finite(c(A, U, F, C)))) return(excluded("missing_components"))
    if (min(A, U, F, C) < 0) return(excluded("negative_component"))
    if (max(abs(A - U - F - C)) > 1e-7) return(excluded("component_sum"))
    if (max(colSums(U)) > 1 + 1e-7) return(excluded("survival_sum"))
    stages <- as.character(stages$MatrixClassOrganized)
    if (!all(stages %in% c("active", "dorm", "prop")) || !any(stages == "active"))
        return(excluded("unclear_active_stage"))
    eig <- eigen(A)
    lambda <- max(Mod(eig$values))
    if (lambda <= 0 || sum(abs(Mod(eig$values) - lambda) < 1e-8) != 1)
        return(excluded("nonunique_or_zero_growth_rate"))
    v <- Re(eig$vectors[, which.min(Mod(eig$values - lambda))])
    v <- v * sign(sum(v))
    v <- v / sum(v)
    # Treat numerical noise around a structurally absent stage as zero.
    if (any(v <= 1e-12)) return(excluded("nonpositive_stable_composition"))
    stopifnot(max(abs(A %*% v - lambda*v)) < 1e-7)
    base <- altered <- v
    for (year in seq_len(10)) {
        base <- drop(A %*% base)
        altered <- drop((A - 0.13*F) %*% altered)
    }
    active <- stages == "active"
    ratio <- sum(altered[active]) / sum(base[active])
    total <- sum(altered) / sum(base)
    stopifnot(ratio > 0, ratio <= 1 + 1e-9, total > 0, total <= 1 + 1e-9)
    list(status = "estimated", active_log_ratio = log(ratio), total_log_ratio = log(total))
}

ledger <- data.frame(matrix_id = m$MatrixID, species = m$SpeciesAccepted, group, study,
                     doi_or_isbn = m$DOI_ISBN, population = m$MatrixPopulation,
                     start_year = m$MatrixStartYear, end_year = m$MatrixEndYear,
                     composite = m$MatrixComposite, treatment = m$MatrixTreatment,
                     split = m$MatrixSplit, captivity = m$MatrixCaptivity,
                     interval = m$ProjectionInterval, status = "outside_design",
                     active_log_ratio = NA_real_, total_log_ratio = NA_real_)
for (j in which(eligible)) {
    result <- project(matched_indices[j])
    ledger[j, names(result)] <- result
}
ok <- subset(ledger, status == "estimated")
coverage <- do.call(rbind, lapply(c("candidate", "reference", "both"), function(g) {
    roster <- if (g == "both") wet else wet[wet$group == g, ]
    singled <- if (g == "both") unique_names else unique_names[unique_names$group == g, ]
    hit <- ledger[ledger$species %in% singled$accepted, ]
    stage <- function(name, df)
        data.frame(group=g, stage=name, species=length(unique(df$species)),
                   studies=length(unique(df$study)), matrices=nrow(df))
    blank <- function(name, n) data.frame(group=g, stage=name, species=n, studies=NA, matrices=NA)
    rbind(blank("wet_roster_rows", nrow(roster)), blank("unique_join_names", nrow(singled)),
          stage("release_match", hit), stage("design_eligible", subset(hit, status != "outside_design")),
          stage("projected", subset(hit, status == "estimated")))
}))
# Within a study/species, use median log ratio across individual matrices.
# Then weight studies equally within a species. Species are the comparison units.
study_results <- aggregate(cbind(active_log_ratio, total_log_ratio) ~ group + species + study, ok, median)
species_results <- aggregate(cbind(active_log_ratio, total_log_ratio) ~ group + species, study_results, mean)
species_results$n_studies <- as.integer(table(factor(study_results$species, levels=species_results$species)))
species_results$n_matrices <- as.integer(table(factor(ok$species, levels=species_results$species)))
species_results$active_loss_pct <- -100*expm1(species_results$active_log_ratio)
species_results$total_loss_pct <- -100*expm1(species_results$total_log_ratio)
out <- args[3]
dir.create(out, recursive=TRUE, showWarnings=FALSE)
write_table <- function(x, filename) write.csv(x, file.path(out, filename), row.names=FALSE,
                                              fileEncoding="UTF-8", na="")
write_table(ledger, "matrix_screen.csv")
write_table(coverage, "coverage.csv")
write_table(species_results, "species.csv")
write_table(unique(ok[c("study", "species", "doi_or_isbn")]), "sources.csv")
print(coverage, row.names=FALSE)
print(species_results[, c("species","group","n_studies","n_matrices","active_loss_pct")], row.names=FALSE)
print(table(ledger$status))
