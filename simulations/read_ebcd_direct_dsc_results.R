library(dscrutils)
library(dplyr)

dscout <- dscquery(dscout = 'cov_decomps_comparison_v4',
                   targets = c('simulate','simulate.pop_sizes','simulate.pi0',
                               'analyze','analyze.ebnm_fn', 'analyze.Kmax_factor', 'analyze.backfit','analyze.additive_term','analyze.off_diagonal',
                               'score','score.threshold','score.result',
                               'symebcovmf_fail_check.result'))

dscout <- as_tibble(dscout)

# save results
# saveRDS(dscout, 'dsc_results_df.rds')
