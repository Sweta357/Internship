input_dir <- "C:\\Users\\thaku\\Desktop\\Internship\\Data_Analysis"
output_dir <-"C:\\Users\\thaku\\Desktop\\Internship\\Data_Analysis\\Internship"
if (!dir.exists(output_dir)){
  dir.create(output_dir)
  
}

files_to_process <- c("DEGs_Data_1.csv", "DEGs_Data_2.csv")
result_list <- list()

classify_gene <- function(logFC, padj) {
  padj[is.na(padj)] <- 1
  logFC[is.na(logFC)] <- 1
  
  status <- ifelse(padj < 0.05 & logFC > 1, "Upregulated",
                   ifelse(padj < 0.05 & logFC < -1, "Downregulated",
                          "Not_Significant"))
  return(status)
}

for (files in files_to_process){
  cat("\nProcessing :" , files , "\n")
  file_path <- file.path(input_dir, files)
  data <- read.csv(file_path, header = TRUE)
  cat("File imported. Checking for missing values...\n")
  
  if ("padj" %in% names(data)){
    missing_count <- sum(is.na(data$padj))
    cat("Missing values in padj :" , missing_count , "\n")
    data$padj[is.na(data$padj)] <- 1
  }
  
  if ("logFC" %in% names(data)){
    missing_value <- sum(is.na(data$logFC))
    cat("Missing values in logFC : " , missing_value , "\n")
    data$logFC[is.na(data$logFC)] <- 1
    
  }
  data$status <- classify_gene(data$logFC, data$padj)
  cat("Gene has been classified")
  result_list[[files]] <- data
  
  output_file_path <- file.path(output_dir, paste0("classification"))
  write.csv(data, output_file_path, row.names = FALSE)
  cat("Results are saved to :", output_file_path, "\n")
  
  gene_counts <- table(data$status)
  cat("Summary counts for", files, "\n")
  print(gene_counts)
}
result_1 = result_list[[1]]

result_2 = result_list[[2]]

save.image(file = "SwetaThakur_Task2_Assignment.RData")


