# global.R
# 全局设置和包加载

options(shiny.maxRequestSize = 200 * 1024^2)
options(shiny.fullstacktrace = TRUE)
options(warn = -1)

# 设置 CRAN 镜像
options(repos = c(CRAN = "https://cloud.r-project.org/"))

# 所需包
packages <- c("shiny", "ggplot2", "dplyr", "data.table", "ggrepel", "tidyr", "openxlsx")

# 加载包
for (pkg in packages) {
  library(pkg, character.only = TRUE)
}

# 自定义主题
volcano_theme <- function() {
  theme_bw(base_size = 12) +
    theme(
      plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
      axis.title = element_text(size = 13, face = "bold"),
      axis.text = element_text(size = 10),
      legend.position = "right",
      legend.title = element_blank(),
      legend.text = element_text(size = 10),
      panel.grid.minor = element_blank(),
      panel.border = element_rect(size = 1.2),
      plot.margin = margin(10, 10, 10, 10)
    )
}