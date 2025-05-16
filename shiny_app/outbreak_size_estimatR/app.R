#
# This is a Shiny web application. You can run the application by clicking
# the 'Run App' button above.
#
# Find out more about building applications with Shiny here:
#
#    https://shiny.posit.co/
#

library(shiny)

# Define UI for application that draws a histogram
ui <- fluidPage(

    # Application title
    titlePanel("Estimate outbreaks sizes from an ML tree"),

    # Sidebar with a slider input for number of bins 
    sidebarLayout(
        sidebarPanel(
            numericInput("clockrate",
                        label = "Evolutionary rate (subs/site/year):",
                        value = 2*10^-4),
            numericInput("genint",
                         label = "Generation Interval (days):",
                         value = 27),
            fileInput("tree_path", "Upload your IQTree .treefile",
                      accept = ".treefile")
        ),

        # Show a plot of the generated distribution
        mainPanel("Estimated proportion of cases sequenced: ",
           textOutput("prop_est"),
           "Estimated total number of cases: ",
           textOutput("size_est")
        )
    )
)

# Define server logic required to draw a histogram
server <- function(input, output) {
  library(ape)
  
    output$prop_est = renderText({
      validate(need(input$tree_path != "", "No data has been uploaded"))
      
      MR = input$clockrate * input$genint/365
      tree = read.tree(input$tree_path$datapath)  
      
        meanbranch = mean(tree$edge.length)
        treetips = length(tree$tip.label)
        
        f = function(p, m = MR, 
                     S = treetips, L = meanbranch){
          2*L*sqrt(p) - (m*(S-p)/(S-1))
          
        }
      
       return(tryCatch(uniroot(f, c(0,1))$root, error=function(err) NA))
      
    })
    
    output$size_est = renderText({
      validate(need(input$tree_path != "", "No data has been uploaded"))
      MR = input$clockrate * input$genint/365
      tree = read.tree(input$tree_path$datapath)  
      
      meanbranch = mean(tree$edge.length)
      treetips = length(tree$tip.label)
      
      f = function(p, m = MR, 
                   S = treetips, L = meanbranch){
        2*L*sqrt(p) - (m*(S-p)/(S-1))
        
      }
      
      prop_seqd = tryCatch(uniroot(f, c(0,1))$root, error=function(err) NA)
      return(treetips/prop_seqd)
    })
}

# Run the application 
shinyApp(ui = ui, server = server)

