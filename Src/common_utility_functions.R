# load pkg and install if needed
install_and_load <- function(package) {
  if (!require(package, character.only = TRUE)) {
    install.packages(package)
    library(package, character.only = TRUE)
  }
}

# loads RData data file and allows to assign it directly to variable
loadRData <- function(file.path) {
  loaded_names <- load(file.path)
  
  if (length(loaded_names) != 1) {
    stop(
      "Expected exactly one object in RData file, but found: ",
      paste(loaded_names, collapse = ", ")
    )
  }
  
  get(loaded_names)
}

# convert beta-value to m-value
beta_to_m <- function(beta, beta_threshold = 1e-3) {
  
  row_names <- rownames(beta)
  col_names <- colnames(beta)
  
  beta <- as.matrix(beta)
  beta <- pmin(pmax(beta, beta_threshold), 1 - beta_threshold)
  m_values <- log2(beta / (1 - beta))
  
  m_values <- as.data.frame(m_values)
  rownames(m_values) <- row_names
  colnames(m_values) <- col_names
  
  m_values
}

# convert m-value to beta-value
m2beta <- function(m) {
  beta <- 2^m / (2^m + 1)
  return(beta)
}

load_clinical_data <- function(train_ids, clinical_path) {
  cat("Loading clinical data...\n")
  clinical_data <- read_csv(clinical_path, show_col_types = FALSE)
  clinical_data <- as.data.frame(clinical_data)
  rownames(clinical_data) <- clinical_data$Sample
  clinical_data <- clinical_data[train_ids, , drop = FALSE]
  
  cat(sprintf("Loaded clinical data for %d samples\n", nrow(clinical_data)))
  return(clinical_data)
}


# Load DNA methylation data and return samples x CpGs
load_methylation_data <- function(sample_ids, methylation_path) {
  
  cat("Loading DNA methylation data...\n")
  
  beta_matrix <- fread(
    methylation_path,
    header = TRUE,
    data.table = FALSE
  )
  
  rownames(beta_matrix) <- beta_matrix[[1]]
  beta_matrix <- beta_matrix[, -1, drop = FALSE]
  
  beta_matrix <- t(beta_matrix)
  beta_matrix <- beta_matrix[sample_ids, , drop = FALSE]
  beta_matrix <- as.data.frame(beta_matrix)
  
  cat(sprintf(
    "Loaded %d samples x %d CpGs\n",
    nrow(beta_matrix),
    ncol(beta_matrix)
  ))
  
  beta_matrix
}
