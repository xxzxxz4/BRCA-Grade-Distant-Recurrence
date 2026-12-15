npj_palette <- c(grade12="#355C7D", grade3="#C65D36", adjusted="#007F86",
                 clinical="#8795A5", text="#263238", auxiliary="#E8EDF2")
npj_theme <- function() ggplot2::theme_classic(base_size=8.25, base_family="Arial") +
  ggplot2::theme(text=ggplot2::element_text(colour=npj_palette[["text"]]),
                 plot.tag=ggplot2::element_text(face="bold", size=10),
                 plot.background=ggplot2::element_rect(fill="white", colour=NA))
