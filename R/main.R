#' @importFrom stats predict
NULL
#' Encode DNA 5-mer sequences into factor columns
#'
#' This function converts a vector of DNA 5-mer strings into a dataframe where
#' each nucleotide position is represented as a factor column with levels
#' \code{A}, \code{T}, \code{C}, and \code{G}. The output is suitable for
#' machine learning prediction using random forest or similar models.
#'
#' @param dna_strings A character vector of equal-length DNA strings (e.g., 5-mers).
#'
#' @return A dataframe where each column is a nucleotide position encoded as a factor.
#'
#' @examples
#' dna_encoding(c("ATCGA", "TGCAT"))
#'
#' @export
dna_encoding <- function(dna_strings){
  nn <- nchar(dna_strings[1])
  seq_m <- matrix(unlist(strsplit(dna_strings, "")), ncol = nn, byrow = TRUE)
  colnames(seq_m) <- paste0("nt_pos", 1:nn)
  seq_df <- as.data.frame(seq_m)
  seq_df[] <- lapply(seq_df, factor, levels = c("A", "T", "C", "G"))
  return(seq_df)
}


#' Predict m6A methylation status for multiple samples
#'
#' This function predicts m6A methylation probability for a dataframe of RNA
#' features, including sequence-derived and structural variables. The output
#' includes predicted probability and binary classification (Positive/Negative).
#'
#' @param ml_fit A trained machine learning model (e.g., randomForest object).
#' @param feature_df A dataframe containing RNA features. Expected columns:
#'   \code{gc_content}, \code{RNA_type}, \code{RNA_region}, \code{exon_length},
#'   \code{distance_to_junction}, \code{evolutionary_conservation},
#'   \code{DNA_5mer}.
#' @param positive_threshold Numeric. Probability cutoff for binary prediction.
#'
#' @return The input dataframe with two new columns:
#'   \itemize{
#'     \item \code{predicted_m6A_prob} — numeric predicted probability
#'     \item \code{predicted_m6A_status} — factor, Positive/Negative
#'   }
#'
#' @importFrom stats predict
#'
#' @examples
#' \dontrun{
#' data(example_df)
#' prediction_multiple(rf_model, example_df)
#' }
#'
#' @export
prediction_multiple <- function(ml_fit, feature_df, positive_threshold = 0.5){
  feature_df$RNA_type <- factor(feature_df$RNA_type,
                                levels = c("mRNA", "lincRNA", "lncRNA", "pseudogene"))
  feature_df$RNA_region <- factor(feature_df$RNA_region,
                                  levels = c("CDS", "intron", "3'UTR", "5'UTR"))
  dna_encoded <- dna_encoding(feature_df$DNA_5mer)
  tmp <- cbind(
    feature_df[, c("gc_content", "RNA_type", "RNA_region",
                   "exon_length", "distance_to_junction", "evolutionary_conservation")],
    dna_encoded
  )
  pred_prob <- predict(ml_fit, tmp, type = "prob")[ , "Positive"]
  feature_df$predicted_m6A_prob <- pred_prob
  feature_df$predicted_m6A_status <- ifelse(pred_prob > positive_threshold, "Positive", "Negative")
  return(feature_df)
}


#' Predict m6A status for a single RNA site
#'
#' A wrapper function around \code{prediction_multiple()} for predicting m6A
#' probability for a single RNA feature set without manually constructing a
#' dataframe. This is user-friendly for simple queries.
#'
#' @param ml_fit A trained machine learning model.
#' @param gc_content Numeric.
#' @param RNA_type One of: \code{mRNA}, \code{lincRNA}, \code{lncRNA}, \code{pseudogene}.
#' @param RNA_region One of: \code{CDS}, \code{intron}, \code{3'UTR}, \code{5'UTR}.
#' @param exon_length Numeric.
#' @param distance_to_junction Numeric.
#' @param evolutionary_conservation Numeric.
#' @param DNA_5mer Character, DNA 5-mer sequence.
#' @param positive_threshold Numeric, cutoff for Positive/Negative.
#'
#' @return A named vector with:
#'   \itemize{
#'     \item \code{predicted_m6A_prob}
#'     \item \code{predicted_m6A_status}
#'   }
#'
#' @examples
#' \dontrun{
#' prediction_single(
#'   ml_fit = rf_model,
#'   gc_content = 0.45,
#'   RNA_type = "mRNA",
#'   RNA_region = "CDS",
#'   exon_length = 120,
#'   distance_to_junction = 30,
#'   evolutionary_conservation = 1.2,
#'   DNA_5mer = "ATCGA"
#' )
#' }
#'
#' @export
prediction_single <- function(ml_fit, gc_content, RNA_type, RNA_region, exon_length,
                              distance_to_junction, evolutionary_conservation, DNA_5mer,
                              positive_threshold = 0.5){
  single_df <- data.frame(
    gc_content = gc_content,
    RNA_type = factor(RNA_type, levels = c("mRNA", "lincRNA", "lncRNA", "pseudogene")),
    RNA_region = factor(RNA_region, levels = c("CDS", "intron", "3'UTR", "5'UTR")),
    exon_length = exon_length,
    distance_to_junction = distance_to_junction,
    evolutionary_conservation = evolutionary_conservation,
    DNA_5mer = DNA_5mer
  )
  res_df <- prediction_multiple(ml_fit, single_df, positive_threshold)
  c(predicted_m6A_prob = res_df$predicted_m6A_prob[1],
    predicted_m6A_status = as.character(res_df$predicted_m6A_status[1]))
}
