*!mkheader_mi version 0.2.0
*!Written 11Dec2026
*!Written by Sergio Venturini and Mehmet Mehmetoglu
*!The following code is distributed under GNU General Public License version 3 (GPL-3)

program mkheader_mi
	version 15.1
	syntax [, DIGits(integer 5) ]

	/* Options:
	   --------
		 digits(integer 5)					--> number of digits to display (default 5)
	 */

	/* Header of the multiple imputation results of plssem_mi and plssemc_mi
	   (reads e()) */

	local method "`e(method)'"
	if ("`method'" == "miboot") {
		local mname "MI-Boot"
	}
	else if ("`method'" == "bootmi") {
		local mname "Boot-MI"
	}
	else {
		local mname "weighted Boot-MI"
	}
	if ("`e(consistent)'" == "") {
		local header "Partial least squares SEM"
	}
	else {
		local header "Consistent partial least squares (PLSc) SEM"
	}
	if ("`e(rawsum)'" != "") {
		local ws "rawsum"
	}
	else if ("`e(wscheme)'" != "") {
		local ws "`e(wscheme)'"
	}

	display
	display as text "Multiple-imputation estimates (`mname')"

	// left column: model settings; right column: sample/imputation figures
	local L1 "`header'"
	local R1 "Number of obs"
	local V1 = e(N)
	if ("`ws'" != "") {
		local L2 "Weighting scheme: {res:`ws'}"
	}
	if ("`method'" == "miboot") {
		local R2 "Imputations"
		local V2 = e(m)
		local R3 "Successful imputations"
		local V3 = e(m_eff)
		local R4 "Bootstrap draws"
		local V4 = e(B)
	}
	else {
		local R2 "Bootstrap samples"
		local V2 = e(B)
		local R3 "Successful samples"
		local V3 = e(B_eff)
		local R4 "Imputations per sample"
		local V4 = e(m)
	}
	if ("`e(rawsum)'" == "") {
		local L3 "Tolerance: {res:`=string(e(tolerance), "%9.`digits'e")'}"
		local L4 "Initialization: {res:`e(init)'}"
	}
	local imp "`e(impmethod)'"
	if ("`imp'" == "pmm") {
		local imp "pmm, `=e(donors)' donors"
	}
	local L5 "Imputation: {res:`imp'}, {res:`=e(burnin)'} iterations"
	if ("`e(admissible_rule)'" == "converged") {
		local R5 "Non-converged fits"
	}
	else {
		local R5 "Inadmissible fits"
	}
	local V5 = e(n_failed_plsc)

	forvalues i = 1/5 {
		display as text `"`L`i''"' _col(49) "`R`i''" _col(72) "=" ///
			as result %7.0f `V`i''
	}
	if (("`method'" == "miboot") & ("`e(inadmissible)'" != "")) {
		tempname nfb
		matrix `nfb' = e(n_failed_boot)
		mata: st_local("nrep", strofreal(sum(editmissing(st_matrix("`nfb'"), 0))))
		local verb = cond("`e(inadmissible)'" == "replace", "replaced", ///
			cond("`e(inadmissible)'" == "drop", "dropped", "kept"))
		display as text "Inadmissible bootstrap draws (`verb')" _col(49) ///
			"Total" _col(72) "=" as result %7.0f `nrep'
	}
end
