#' Runs samtools to filter reads on BAM/SAM files based on their mapping quality.
#'
#' @param input Input BAM/SAM files/paths.
#' @param output Mapped reads in the given reference genome.
#' @param mapping_quality Value from 0 to 60, to filter reads with mapping quality equal or above the given value.
#' @param output_format Format for the output of the mapping file (bam/sam), default is "bam' for binary file.
#'
#' @importFrom rlang .data
#' @export
#'
#' @examplesIf Sys.which("samtools") != ""
#' #1. Load .fastq test file
#' temp_map <- system.file("extdata", "test_mapped.bam", package = "AEkcompgen")
#' #2. Run filter_mapping_quality function
#' filter_mapping_quality(input = temp_map,
#'  output = "test_mapped",
#'  mapping_quality = 30
#'  )
#' #3. Unlink ouput file
#' unlink("test_mapped.bam")
#'
filter_mapping_quality <- function(input,
                    output,
                    mapping_quality,
                    output_format = "bam"
                    ){
  #Check if needed programs are installed
  #Verify if bwa is intalled and in users path
  if (Sys.which("samtools") == "") {
    stop(
      "ERROR: The program 'samtools' was not found in the system\n
      Please check if it's installed and add it to your system's path or environment\n
      Recommendation: Install it via Conda",
      call. = FALSE
    )
  }

  #Check if files are available in the path given.
  #Check if file exists in the given path
  if(!all(file.exists(c(input)))){
    stop("ERROR: Input file was  not found in the given path.")
  }

  #Check if the output_format is bam or sam
  if(output_format != "sam"  && output_format !="bam"){
    stop("ERROR: Output file extension given must be 'sam' or 'bam'")
  }

  #Check if variable is a number
  if(!is.numeric(mapping_quality)){
    stop("ERROR: The mapping quality should be a numeric variable, between 0 and 60")
  }else{
    if(mapping_quality < 0 || mapping_quality > 60){
      stop("ERROR: The mapping quality value should be between 0 and 60")
    }
  }

  #Run samtools view to filter mapping quality
  message(glue::glue("Sorting and filtering mapping quality with quality of {mapping_quality}..."))
  #If wanted output is sam save the output as sam file
  system(glue::glue("samtools view -h -q {mapping_quality} {input} | samtools sort -o {output}.{output_format}"))

}
