\name{BuildModule7HeatmapWidget}
\alias{BuildModule7HeatmapWidget}
\title{Build an Interactive Module 7 Heatmap}
\usage{
BuildModule7HeatmapWidget(payload, table = "taxonomy", category = "all",
  metadata.mode = "group", metadata.field = NULL,
  data.source = "norm", palette = "blackLight")
}
\arguments{
  \item{payload}{JSON string produced by \code{BuildModule7HeatmapPayload}.}
  \item{table}{Either \code{"taxonomy"} or \code{"function"}.}
  \item{category}{Module category to display, or \code{"all"}.}
  \item{metadata.mode}{Use \code{"group"} or \code{"sample_id"} for sample labels.}
  \item{metadata.field}{Metadata column used to define sample groups.}
  \item{data.source}{Use \code{"norm"} for TSS values or \code{"raw"} for original values.}
  \item{palette}{One of \code{"blackLight"}, \code{"whiteDeep"}, or \code{"grayGreen"}.}
}
\value{
  A JSON string containing an interactive Plotly widget rendered with
  MicrobiomeAnalyst's \code{iheatmapr} plotting path.
}
\description{
  Builds a Module 7 heatmap using the existing MicrobiomeAnalyst interactive
  heatmap renderer. Samples are hierarchically clustered within selected
  metadata groups, and module features are clustered within their categories.
}
