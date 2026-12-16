suppTableName <- function(fileName_v, num_v = "Extra", base_v = "suppTable") {
  #' suppTableName
  #' @description Change fig name for supp table name
  #' @param fileName_v filename of the figure that table is associated with
  #' @param num_v the number of the supp table. Default is extra for all the other stuff that's "just in case"
  #' @param base_v base name pattern for supplementary tables in the output dir.
  #' @return character with base_v added as prefix to fileName_v and pdf changed to xlsx
  #' @export
  
  prefix_v <- paste0(base_v, num_v, "_")
  name_v <- paste0(prefix_v, gsub("pdf", "xlsx", fileName_v))
  return(name_v)
  
}
