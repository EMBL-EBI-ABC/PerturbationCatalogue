# PSIS cutoff-tie regression fixture

This fixture stores generated log likelihoods from four observations in the
CmdStan 2.37.0 smoke fit. Observations 1, 129, 283 and 500 have 200 retained draws
from each of two chains. Observations 129 and 283 have importance ratios tied
at the tail cutoff. See the [fixture notes](../README.md) for the input data.

The fitter selects the last
`ceil(min(0.2 * draws, 3 * sqrt(draws / relative_eff)))` order statistics,
including any tied values in that range. It uses the pinned ArviZ GPD fit and
inverse-CDF routines to smooth that tail.
