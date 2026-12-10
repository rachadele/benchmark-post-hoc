# Per-cohort limma-voom DE for each pipeline subclass type and each candidate merge, from the existing
# v2.2.0 10-cohort pseudobulks (no new pseudobulking, no Gemma). A merged type is the sum of its members'
# pseudobulk counts, expressing-cell counts, kept cells and library sizes per donor, which equals
# pseudobulking the merged label (pseudobulks are sums over cells).
# Method per cohort follows psychENCODE-reanalysis/bin/limma_voom_analysis.R (same log-CPM, gene filters,
# voom, lmFit, eBayes, BH), with three changes needed to fit one cohort at a time:
#   * donors need >= MIN_CELLS kept cells of the type, and the cohort needs >= MIN_DONORS such donors;
#   * factors with one level in the cohort (Disorder, sex, ancestry) and PMI when missing for all donors
#     are left out of the design; PMI is imputed with the cohort median, not the 10-cohort median;
#   * if residual df < 3, ancestry and then PMI are dropped.
# Writes, per unit: data/t/<unit>.tsv.gz (gene x cohort|contrast moderated t), and appends to
# fits.tsv (unit, cohort, donors, design, contrast, n_genes, n_de_fdr05).
# Run: Rscript per_cohort_limma.R <outdir>
suppressPackageStartupMessages({ library(limma); library(edgeR); library(data.table) })
args <- commandArgs(TRUE); OUT <- args[1]
MIN_CELLS <- 10; MIN_DONORS <- 10
REPO <- "/space/grp/rschwartz/rschwartz/psychENCODE-reanalysis"
PB <- file.path(REPO, "results_v2.2.0_limma_10cohort_2026-12/pseudobulks/pavlab_subclass/ct_10")
PBV <- file.path(REPO, "results_subclassvasc_limma_10cohort_2026-12-09/pseudobulks/pavlab_subclass/ct_10")
META <- file.path(REPO, "results_v2.2.0_limma_10cohort_2026-12/meta")
dir.create(file.path(OUT, "data/t"), recursive = TRUE, showWarnings = FALSE)

S <- c(IT = "L2.3.6.intratelencephalic.projecting.glutamatergic.neuron",
       `L5 ET` = "L5.extratelencephalic.projecting.glutamatergic.cortical.neuron",
       `L6 CT` = "corticothalamic.projecting.glutamatergic.cortical.neuron",
       L6b = "L6b.glutamatergic.cortical.neuron", `L5/6 NP` = "near.projecting.glutamatergic.cortical.neuron",
       LAMP5 = "lamp5.GABAergic.cortical.interneuron", SNCG = "sncg.GABAergic.cortical.interneuron",
       PAX6 = "PAX6.GABAergic.cortical.interneuron", VIP = "VIP.GABAergic.interneuron",
       PVALB = "pvalb.GABAergic.cortical.interneuron", Chand = "chandelier.pvalb.GABAergic.cortical.interneuron",
       SST = "sst.GABAergic.cortical.interneuron", PC = "pericyte", VLMC = "vascular.leptomeningeal.cell",
       SMC = "smooth.muscle.cell", Endo = "endothelial.cell", Erythroid = "erythroid.lineage.cell",
       Astro = "astrocyte", Oligo = "oligodendrocyte", OPC = "oligodendrocyte.precursor.cell",
       Micro = "microglial.cell", Macrophage = "macrophage", Myeloid = "myeloid.cell", `T Cell` = "T.cell",
       `B Cell` = "B.cell")
stopifnot(all(dir.exists(file.path(PB, S))), length(setdiff(list.dirs(PB, FALSE, FALSE), c("", S))) == 0)
MERGES <- list(c("PC", "VLMC"), c("SMC", "VLMC"), c("Endo", "VLMC"), c("Endo", "PC"), c("Endo", "SMC"),
               c("Endo", "Erythroid"), c("PC", "SMC"), c("IT", "L5 ET"), c("L6 CT", "L6b"), c("IT", "L6b"),
               c("L5 ET", "L6b"), c("IT", "L5/6 NP"), c("SNCG", "PAX6"), c("PVALB", "Chand"), c("LAMP5", "SNCG"),
               c("VIP", "SNCG"), c("LAMP5", "PAX6"), c("PAX6", "SST"), c("PVALB", "SST"), c("LAMP5", "SST"),
               c("Myeloid", "T Cell"), c("LAMP5", "SNCG", "PAX6"), c("Endo", "PC", "SMC", "VLMC"))
units <- c(lapply(names(S), function(x) list(name = x, members = x, src = "v2.2.0 subclass")),
           lapply(MERGES, function(m) list(name = paste(m, collapse = " + "), members = m, src = "sum of v2.2.0")),
           list(list(name = "Vascular (subclassvasc run)", members = "brain.vascular.cell", src = "subclassvasc")))

meta <- rbindlist(lapply(list.files(META, "_sample_meta.tsv$", full.names = TRUE), fread,
                         colClasses = "character"), fill = TRUE)
meta[Disorder %in% c("control", "Control"), Disorder := "Control"]
meta[, Age_death := as.numeric(gsub("\\+", "", Age_death))]
meta[, PMI := suppressWarnings(as.numeric(PMI))]
setnames(meta, "1000G_ancestry", "X1000G_ancestry")
setkey(meta, Individual_ID)

rd <- function(p) { m <- fread(p); g <- m$feature_name; m <- as.matrix(m[, -"feature_name"]); rownames(m) <- g; m }
load_unit <- function(u) {
  if (u$src == "subclassvasc") {
    d <- file.path(PBV, u$members); cc <- fread(file.path(PBV, "cell_counts.tsv"), colClasses = c(sample = "character"))
    ctn <- u$members
  } else { d <- file.path(PB, S[u$members]); cc <- fread(file.path(PB, "cell_counts.tsv"), colClasses = c(sample = "character")); ctn <- unname(S[u$members]) }
  cnt <- NULL; nc <- NULL
  for (k in seq_along(d)) {
    a <- rd(file.path(d[k], paste0(basename(d[k]), "_pseudobulk_matrix.tsv.gz")))
    b <- rd(file.path(d[k], paste0(basename(d[k]), "_gene_ncells.tsv.gz")))
    if (is.null(cnt)) { cnt <- a; nc <- b } else {
      stopifnot(identical(rownames(a), rownames(cnt)), identical(rownames(b), rownames(nc)))
      s <- union(colnames(cnt), colnames(a))
      pad <- function(m) { z <- matrix(0, nrow(m), length(s), dimnames = list(rownames(m), s)); z[, colnames(m)] <- m; z }
      cnt <- pad(cnt) + pad(a); nc <- pad(nc) + pad(b)
    }
  }
  cc <- cc[cc$ct %in% ctn, .(n_kept = sum(n_kept), lib_size = sum(lib_size)), by = .(study, sample)]
  list(cnt = cnt, nc = nc, cc = cc)
}

fit_cohort <- function(cnt, nc, lib, m) {
  m <- copy(m)
  if (all(is.na(m$PMI))) m[, PMI := NULL] else m[is.na(PMI), PMI := median(m$PMI, na.rm = TRUE)]
  terms <- c("Disorder", "Age_death", "PMI", "Biological_Sex", "X1000G_ancestry")
  terms <- terms[terms %in% names(m)]
  terms <- terms[sapply(terms, function(v) length(unique(m[[v]])) > 1)]
  m[, Disorder := relevel(factor(Disorder), ref = if ("Control" %in% Disorder) "Control" else sort(unique(Disorder))[1])]
  for (drop in list(NULL, "X1000G_ancestry", c("X1000G_ancestry", "PMI"))) {
    tt <- setdiff(terms, drop)
    des <- model.matrix(as.formula(paste("~", paste(c("1", tt), collapse = " + "))), data = as.data.frame(m))
    kc <- qr(des)$pivot[seq_len(qr(des)$rank)]; des <- des[, sort(kc), drop = FALSE]
    if (nrow(des) - ncol(des) >= 3) break
  }
  if (nrow(des) - ncol(des) < 3) return(NULL)
  nm <- colnames(des)
  nm[nm == "(Intercept)"] <- "Intercept"
  for (f in c("Disorder", "Biological_Sex", "X1000G_ancestry")) {
    hit <- startsWith(nm, f) & nm != f
    if (any(hit)) nm[hit] <- paste0(f, "_", make.names(substring(nm[hit], nchar(f) + 1)), "_vs_", make.names(levels(factor(m[[f]]))[1]))
  }
  colnames(des) <- nm
  cnt <- cnt[rowSums(nc) >= 3, , drop = FALSE]
  if (ncol(cnt) >= 4) cnt <- cnt[apply(cnt, 1, var) > 0, , drop = FALSE]
  lc <- t(log2(t(cnt + 0.5) / (lib + 1) * 1e6))
  cnt <- cnt[apply(lc, 1, var) >= 0.01, , drop = FALSE]
  v <- voom(cnt, des, lib.size = lib)
  fit <- eBayes(lmFit(v, des))
  keep <- setdiff(colnames(des), "Intercept")
  list(t = fit$t[, keep, drop = FALSE],
       nde = sapply(keep, function(k) sum(p.adjust(fit$p.value[, k], "BH") < 0.05)),
       design = paste(setdiff(colnames(des), "Intercept"), collapse = ";"))
}

fits <- list()
for (u in units) {
  t0 <- Sys.time()
  L <- load_unit(u)
  cols <- list()
  for (co in sort(unique(L$cc$study))) {
    cc <- L$cc[study == co & n_kept >= MIN_CELLS & sample %in% colnames(L$cnt) & sample %in% meta$Individual_ID]
    if (nrow(cc) < MIN_DONORS) { fits[[length(fits) + 1]] <- data.table(unit = u$name, cohort = co, donors = nrow(cc), design = "too few donors", contrast = NA, n_genes = NA, n_de_fdr05 = NA); next }
    m <- meta[cc$sample]
    r <- fit_cohort(L$cnt[, cc$sample, drop = FALSE], L$nc[, cc$sample, drop = FALSE], setNames(cc$lib_size, cc$sample), m)
    if (is.null(r)) { fits[[length(fits) + 1]] <- data.table(unit = u$name, cohort = co, donors = nrow(cc), design = "residual df < 3", contrast = NA, n_genes = NA, n_de_fdr05 = NA); next }
    fits[[length(fits) + 1]] <- data.table(unit = u$name, cohort = co, donors = nrow(cc), design = r$design,
                                           contrast = colnames(r$t), n_genes = nrow(r$t), n_de_fdr05 = r$nde)
    for (k in colnames(r$t)) cols[[paste(co, k, sep = "|")]] <- data.table(gene = rownames(r$t), t = r$t[, k])
  }
  if (length(cols)) {
    w <- Reduce(function(a, b) merge(a, b, by = "gene", all = TRUE),
                lapply(names(cols), function(k) setnames(copy(cols[[k]]), "t", k)))
    fwrite(w, file.path(OUT, "data/t", paste0(gsub("[^A-Za-z0-9]+", "_", u$name), ".tsv.gz")), sep = "\t")
  }
  message(u$name, ": ", length(cols), " cohort-contrasts, ", round(as.numeric(Sys.time() - t0, units = "secs")), " s")
}
fwrite(rbindlist(fits), file.path(OUT, "fits.tsv"), sep = "\t")
message("done ", Sys.time())
