introduced_error = function(n_seqs, max_N){
  N_hypothetical = seq(from = n_seqs, to = max_N, length.out = 1000)
  e_values = c()
  for(N in N_hypothetical){
    p = n_seqs/N
    possible_error = (1/p)/((N - 1)/((p*N)-1))
    e_values = append(e_values, possible_error)
  }
  
  return(e_values)
    
}



