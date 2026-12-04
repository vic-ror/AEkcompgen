#' Saves a dataframe in the fasta file format
#'
#' @param dataframe A dataframe with a id and seq collumn
#' @param fasta_name The name for the output fasta file
#'
#' @return A fasta file.
#' @export
#' @importFrom rlang .data
#'
#' @examples
#' # 1. Create temporary dataframe
#' dataframe_example <- data.frame(id = c("seq1", "seq2", "seq3"),
#'  seq = c("ATATA", "TATAT", "ACGTA"))
#'
#' # 2. Run function with  dataframe
#' dataframe_to_fasta(dataframe_example, fasta_name = "df_to_fasta_example")
#' # 3. View result
#' unlink("df_to_fasta_example.fasta")


dataframe_to_fasta <- function(dataframe, fasta_name){
  renamed_df <- dataframe |> dplyr::mutate(id = glue::glue(">{.data$id}"))

  fasta <- tidyr::pivot_longer(renamed_df, cols = c(.data$id, .data$seq)) |>
    dplyr::select(.data$value)

  utils::write.table(fasta, file = glue::glue("{fasta_name}.fasta"), col.names = FALSE, row.names = FALSE, quote = FALSE)

  return("fasta file saved :3")
}
