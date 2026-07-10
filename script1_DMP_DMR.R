
list_of_packages <- c(
  "minfi",
  "minfiData",
  "sva",
  "dplyr",
  "tidyr",
  "FlowSorted.Blood.EPIC"
)

lapply(list_of_packages, require, character.only = TRUE)

add_annotation <- function(sample_sheet = sampleSheet, annotation = anno, data = dat) {
  expected_sample_ids <- paste(
    sample_sheet$Sentrix_ID,
    sample_sheet$Sentrix_Position,
    sep = "_"
  )

  if (all(colnames(data) == expected_sample_ids)) {
    colnames(data) <- sample_sheet$Sample_ID
    data <- data[rownames(data) %in% rownames(annotation), ]
    annotation <- annotation[rownames(annotation) %in% rownames(data), ] %>%
      dplyr::select(-Name)
    data <- data[rownames(annotation), ]

    cbind(annotation, data)
  } else {
    stop("SentrixID_Position doesn't match column names")
  }
}

annotate_dm <- function(sample_sheet = sampleSheet, annotation = anno, data = dat) {
  data <- data[rownames(data) %in% rownames(annotation), ]
  annotation <- annotation[rownames(annotation) %in% rownames(data), ] %>%
    dplyr::select(-Name)
  data <- data[rownames(annotation), ]

  cbind(data, annotation)
}

rg_set <- read.metharray.exp(targets = targets)

rg_set@annotation <- c(
  array = "IlluminaHumanMethylationEPICv2",
  annotation = "20a1.hg38"
)

pheno_data <- pData(rg_set)
manifest <- getManifest(rg_set)

m_set <- preprocessRaw(rg_set)
m_set@annotation <- c(
  array = "IlluminaHumanMethylationEPICv2",
  annotation = "20a1.hg38"
)

anno <- as.data.frame(getAnnotation(m_set)) %>%
  dplyr::select(colnames(annoShort))

methylated <- as.data.frame(getMeth(m_set))
unmethylated <- as.data.frame(getUnmeth(m_set))

methylated_intensity <- add_annotation(
  sample_sheet = sampleSheet,
  annotation = anno,
  data = methylated
)

unmethylated_intensity <- add_annotation(
  sample_sheet = sampleSheet,
  annotation = anno,
  data = unmethylated
)

ratio_set <- ratioConvert(m_set, what = "both", keepCN = TRUE)

gr_set <- preprocessFunnorm(rg_set)
gr_set@annotation <- c(
  array = "IlluminaHumanMethylationEPICv2",
  annotation = "20a1.hg38"
)

snps <- getSnpInfo(gr_set)
gr_set <- addSnpInfo(gr_set)
gr_set <- dropLociWithSnps(gr_set, snps = c("SBE", "CpG"), maf = 0)

beta <- as.data.frame(getBeta(gr_set))
m_values <- as.data.frame(getM(gr_set))
copy_number <- as.data.frame(getCN(gr_set))

anno <- as.data.frame(getAnnotation(gr_set)) %>%
  dplyr::select(colnames(annoShort))

beta_value_matrix <- add_annotation(
  sample_sheet = sampleSheet,
  annotation = anno,
  data = beta
)

m_value_matrix <- add_annotation(
  sample_sheet = sampleSheet,
  annotation = anno,
  data = m_values
)

copy_number_matrix <- add_annotation(
  sample_sheet = sampleSheet,
  annotation = anno,
  data = copy_number
)

qc <- getQC(m_set)
plotQC(qc)

densityPlot(m_set, sampGroups = pheno_data$Sample_Group)
densityBeanPlot(
  m_set,
  sampGroups = pheno_data$Sample_Group,
  sampNames = pheno_data$Sample_Name
)

controlStripPlot(
  rg_set,
  controls = "BISULFITE CONVERSION I",
  sampNames = pheno_data$Sample_Name,
  xlim = c(4, 16)
)

controlStripPlot(
  rg_set,
  controls = "BISULFITE CONVERSION II",
  sampNames = pheno_data$Sample_Name,
  xlim = c(4, 16)
)

predicted_sex <- getSex(gr_set, cutoff = -2)$predictedSex
plotSex(gr_set, id = pheno_data$Sample_Name)

beta <- getBeta(gr_set)
sample_group <- pData(gr_set)$Sample_Group

dmp <- dmpFinder(
  beta,
  pheno = sample_group,
  qCutoff = 0.05,
  type = "categorical"
)

sentrix_id <- paste(
  sampleSheet$Sentrix_ID,
  sampleSheet$Sentrix_Position,
  sep = "_"
)

if (all(colnames(beta) == sentrix_id)) {
  betaAvg <- as.data.frame(beta) %>%
    filter(rownames(beta) %in% rownames(dmp)) %>%
    mutate(Probe_ID = rownames(.)) %>%
    rowwise() %>%
    mutate(
      MM_beta = mean(c_across(sentrix_id[sampleSheet$Sample_Group == "MM"]), na.rm = TRUE),
      MGUS_beta = mean(c_across(sentrix_id[sampleSheet$Sample_Group == "MGUS"]), na.rm = TRUE),
      beta_log2FC = log2(MM_beta / MGUS_beta)
    ) %>%
    as.data.frame() %>%
    dplyr::select(Probe_ID, MM_beta, MGUS_beta, beta_log2FC)

  dmp_data <- dmp[betaAvg$Probe_ID, ]
  dmp_out <- cbind(dmp_data, betaAvg) %>%
    dplyr::select(-Probe_ID)
} else {
  stop("SentrixID_Position doesn't match column names")
}

anno <- as.data.frame(getAnnotation(gr_set)) %>%
  dplyr::select(colnames(annoShort))

dmp_q0.05 <- annotate_dm(
  sample_sheet = sampleSheet,
  annotation = anno,
  data = dmp_out
)

pheno <- pData(gr_set)$Sample_Group
design_matrix <- model.matrix(~ pheno)

dmrs <- bumphunter(
  gr_set,
  design = design_matrix,
  cutoff = 0.08,
  B = 1000,
  type = "Beta"
)
