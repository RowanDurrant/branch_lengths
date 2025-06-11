# Hello, world!
#
# This is an example function named 'hello'
# which prints 'Hello, world!'.
#
# You can learn more about package authoring with RStudio at:
#
#   https://r-pkgs.org
#
# Some useful keyboard shortcuts for package authoring:
#
#   Install Package:           'Cmd + Shift + B'
#   Check Package:             'Cmd + Shift + E'
#   Test Package:              'Cmd + Shift + T'

estimateOutbreakSize = function(subrate, genint, tree, treefile = T, tree.means = F, no.tips = NA){

  f = function(p, m = MR,
               S = tips, L = mean_branchlength){
    2*L*sqrt(p) - (m*(S-p)/(S-1))
  }

  if(length(subrate) == 1 | length(genint) == 1){

    MR = mean(subrate)*mean(genint)

    if(treefile == T){
      tips = length(tree$tip.label)
      mean_branchlength = mean(tree$edge.length)
      }else{
      tips = length(tree)
      mean_branchlength = mean(tree)
      }

    estimate_meanbranch_uniroot = tryCatch(uniroot(f, c(0,1))$root, error=function(err) NA)
    return(estimate_meanbranch_uniroot)
    }

  else{
    logPost <- function(dat, psamps){
      d <- log(dat)
      sig <- sd(d)
      mu <- mean(d)
      n <- length(d)
      musamp <- rnorm(psamps, mu, sig/sqrt(n))
      sigsamp <- sig*rchisq(psamps, n)/n
      return(exp(musamp+sigsamp^2/2))
    }

    SI_posterior = logPost(genint, length(subrate))

    MRs = subrate * SI_posterior

    if(treefile == T){
      tips = length(tree$tip.label)
      mean_branchlength = mean(tree$edge.length)

      for(i in 1:length(MRs)){

        MR = MRs[i]

        estimate_meanbranch_uniroot = tryCatch(uniroot(f, c(0,1))$root, error=function(err) NA)

        posterior_estimates = append(posterior_estimates, estimate_meanbranch_uniroot)

      }

      out_vect = c("mean_proportion" = mean(posterior_estimates, na.rm = T),
                   "95_lower_proportion" = unname(quantile(posterior_estimates, 0.025, na.rm = T)),
                   "95_upper_proportion" = unname(quantile(posterior_estimates, 0.975, na.rm = T)),
                   "mean_size" = tips/mean(posterior_estimates, na.rm = T),
                   "95_lower_size" = tips/unname(quantile(posterior_estimates, 0.975, na.rm = T)),
                   "95_upper_size" = tips/unname(quantile(posterior_estimates, 0.025, na.rm = T))
      )
      return(out_vect)

    }
    else if(tree.means == T){
      tips = no.tips
      posterior_estimates = c()

      for(i in 1:length(MRs)){

        MR = MRs[i]
        mean_branchlength = sample(tree, 1)

        estimate_meanbranch_uniroot = tryCatch(uniroot(f, c(0,1))$root, error=function(err) NA)

        posterior_estimates = append(posterior_estimates, estimate_meanbranch_uniroot)

      }

      out_vect = c("mean_proportion" = mean(posterior_estimates, na.rm = T),
                   "95_lower_proportion" = unname(quantile(posterior_estimates, 0.025, na.rm = T)),
                   "95_upper_proportion" = unname(quantile(posterior_estimates, 0.975, na.rm = T)),
                   "mean_size" = tips/mean(posterior_estimates, na.rm = T),
                   "95_lower_size" = tips/unname(quantile(posterior_estimates, 0.975, na.rm = T)),
                   "95_upper_size" = tips/unname(quantile(posterior_estimates, 0.025, na.rm = T))
      )
      return(out_vect)
    }
    else{
      tips = length(tree)
      mean_branchlength = mean(tree)

      posterior_estimates = c()

      for(i in 1:length(MRs)){

        MR = MRs[i]
        estimate_meanbranch_uniroot = tryCatch(uniroot(f, c(0,1))$root, error=function(err) NA)

        posterior_estimates = append(posterior_estimates, estimate_meanbranch_uniroot)

      }

      out_vect = c("mean_proportion" = mean(posterior_estimates, na.rm = T),
                   "95_lower_proportion" = unname(quantile(posterior_estimates, 0.025, na.rm = T)),
                   "95_upper_proportion" = unname(quantile(posterior_estimates, 0.975, na.rm = T)),
                   "mean_size" = tips/mean(posterior_estimates, na.rm = T),
                   "95_lower_size" = tips/unname(quantile(posterior_estimates, 0.975, na.rm = T)),
                   "95_upper_size" = tips/unname(quantile(posterior_estimates, 0.025, na.rm = T))
      )
      return(out_vect)}

    }

}
