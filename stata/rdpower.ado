********************************************************************************
* RDPOW: power calculation for Regression Discontinuity Designs
* Authors: Matias D. Cattaneo, Rocio Titiunik, Gonzalo Vazquez-Bare
********************************************************************************
*!version 3.0.2 29-Dec-2026

capture program drop rdpower
program define rdpower, rclass
	version 16.0
	rdpow `0'
	return add
end
