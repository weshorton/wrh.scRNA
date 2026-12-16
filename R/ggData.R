ggData <- function(plot_gg, featName_v = "Gene", idName_v) {
  #' ggData
  #' @description Get data from ggplot in specific format (maybe only works for dotplots?)
  #' @param plot_gg ggplot object
  #' @param featName_v name for the rows of the ggplot, usually "Gene" for my purposes
  #' @param idName_v usually "Treatment" or whatever the grouping variable for the plot was.
  #' @return data.table same size as plot
  #' @export
  
  data_dt <- as.data.table(plot_gg@data)
  colnames(data_dt)[colnames(data_dt) == "features.plot"] <- featName_v
  colnames(data_dt)[colnames(data_dt) == "id"] <- idName_v
  return(data_dt)
  
}
