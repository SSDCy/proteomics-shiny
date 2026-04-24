# ui.R
fluidPage(
  titlePanel("植物蛋白质组火山图分析平台"),
  
  sidebarLayout(
    sidebarPanel(
      width = 3,
      fileInput("file_upload", "上传 TXT 原始数据", 
                accept = c(".txt", ".tsv")),
      
      hr(),
      
      h4("自定义阈值"),
      numericInput("fc_up", "显著上调：FC >", 
                   value = 1.2, min = 1, step = 0.1),
      numericInput("fc_down", "显著下调：FC <", 
                   value = 0.84, min = 0, max = 1, step = 0.01),
      numericInput("p_cut", "P-value <", 
                   value = 0.05, min = 0.0001, max = 1, step = 0.01),
      hr(),
      
      uiOutput("select_period"),
      hr(),
      
      # 图片下载选项
      h4("下载图表"),
      selectInput("plot_format", "图片格式", 
                  choices = c("PNG" = "png", "PDF" = "pdf", "SVG" = "svg"),
                  selected = "png"),
      numericInput("plot_width", "宽度（英寸）", 
                   value = 10, min = 5, max = 20, step = 0.5),
      numericInput("plot_height", "高度（英寸）", 
                   value = 8, min = 5, max = 20, step = 0.5),
      numericInput("plot_dpi", "分辨率（DPI，仅PNG）", 
                   value = 300, min = 72, max = 600, step = 50),
      downloadButton("download_plot", "下载火山图", 
                     style = "width:100%; margin-top:5px; margin-bottom:10px;"),
      br(),
      
      downloadButton("download_excel", "📊 下载完整Excel结果", 
                     style = "width:100%; background:#27ae60; color:white; margin:5px 0;"),
      downloadButton("download_data", "📄 下载当前分组CSV", 
                     style = "width:100%; margin:5px 0;"),
      
      br(), br(),
      
      helpText("使用说明：",
               "1. 上传TXT文件（制表符分隔）",
               "2. 设置差异阈值",
               "3. 选择比较时期",
               "4. 自动生成火山图",
               "5. 可下载完整结果数据",
               "6. 火山图显示：Up(Increase) / Down(Decrease)")
    ),
    
    mainPanel(
      h3(textOutput("status_text"), style = "color:#1a73e8; font-weight:bold;"),
      plotOutput("volcano_plot", height = "650px"),
      hr(),
      helpText("注：完整蛋白信息、分组结果请下载 Excel / CSV 文件查看")
    )
  )
)