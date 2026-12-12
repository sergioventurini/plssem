*!plssemplot version 0.5.0
*!Written 12Dec2026
*!Written by Sergio Venturini and Mehmet Mehmetoglu
*!The following code is distributed under GNU General Public License version 3 (GPL-3)

program plssemplot
	version 15.1

  local ismi = (e(cmd) == "mi estimate")

  if (`ismi') {
    display as error "plssem postestimation is not available after multiple imputation"
    exit
  }

	if (("`e(cmd)'" != "plssem") & ("`e(cmd)'" != "plssemc")) {
		// path diagrams are also available after plssem_mi and plssemc_mi
		local zero `"`0'"'
		capture syntax [, INnermodel OUTermodel * ]
		local isdiag = ("`innermodel'`outermodel'" != "")
		local 0 `"`zero'"'
		if (!(inlist("`e(cmd)'", "plssem_mi", "plssemc_mi") & `isdiag')) {
			error 301
		}
	}
	
	tempname results eresults
	_return hold `results'
	_return restore `results' , hold
	_estimates hold `eresults', copy restore
	capture nobreak noisily {
		_plssemplot `0'
	}
	local rc = _rc
	_return restore `results'
	_estimates unhold `eresults'
	if (`rc') {
		exit `rc'
	}
end

program _plssemplot
	syntax [, INnermodel OUTermodel STats(varlist min=1 max=1) SCores ///
		Crossloadings Loadings OUTERWeights * ]

	// path diagrams (innermodel and outermodel) [[SV 12Dec2026]]
	if (("`innermodel'" != "") & ("`outermodel'" != "")) {
		display as error "only one of 'innermodel' and 'outermodel' can be specified"
		exit 198
	}
	if (("`innermodel'" != "") | ("`outermodel'" != "")) {
		if ("`stats'`scores'`crossloadings'`loadings'`outerweights'" != "") {
			display as error "'innermodel' and 'outermodel' cannot be combined with other plssemplot options"
			exit 198
		}
		if ("`innermodel'" != "") local what "inner"
		else local what "outer"
		_plssemplot_diagram, what(`what') `options'
		exit
	}
	if (`"`options'"' != "") {
		local 0 `", `options'"'
		syntax [, NOOPTION ]
	}

	tempvar __touse__
	quietly generate `__touse__' = e(sample)

  local tempnamelist

	// check that estimation sample has not changed
	// checkestimationsample
	
	local props = e(properties)
	local struct "structural"
	local isstruct : list struct in props
	local rawsum "rawsum"
	local israwsum : list rawsum in props
	local knnimp "knn"
	local isknnimp : list knnimp in props
	local meanimp "mean"
	local ismeanimp : list meanimp in props
	if (`isknnimp') {
		local missing "knn"
	}
	else if (`ismeanimp') {
		local missing "mean"
	}
	else {
		local missing ""
	}

	if ("`stats'" != "") {
		tempname loads lv
		matrix `loads' = e(loadings)
		local num_ind = rowsof(`loads')
		local num_lv = colsof(`loads')
		local loads_cn : colnames `loads'
		local loads_rn : rownames `loads'
		local pos_lv : list posof "`stats'" in loads_cn
		matrix `lv' = `loads'[1..`num_ind', `pos_lv']
		forvalues i = 1/`num_ind' {
			if (!missing(`lv'[`i', 1])) {
				local ind_lv : word `i' of `loads_rn'
				local block_lv "`block_lv' `ind_lv'"
			}
		}
		
		if ("`missing'" != "") {
			/* Save original data set */
			local allindicators = e(mvs)
			tempname original_data
      local tempnamelist "`tempnamelist' `original_data'"
			mata: `original_data' = st_data(., "`: list uniq allindicators'", "`__touse__'")
			
			/* Recovery of missing values */
			// record the storage types and recast to double, so that the imputed
			// values are stored exactly [[SV 11Dec2026]]
			local origvars : list uniq allindicators
			local origtypes ""
			foreach var of local origvars {
			  local origtypes "`origtypes' `: type `var''"
			  quietly recast double `var'
			}
			mata: st_store(., tokens("`: list uniq allindicators'"), "`__touse__'", ///
				st_matrix("e(imputed_data)"))
		}
		
		quietly summarize `block_lv' if `__touse__'
		local jsize = (r(max) - r(min))*.15
		if ("`missing'" == "") {
			local stats_title "`stats'"
		}
		else {
			local stats_title "`stats' (imputed)"
		}
		graph matrix `block_lv' if `__touse__', half title(`stats_title') ///
			maxes(ylab(#6, grid) xlab(#6, grid)) msymbol(oh) jitter(`jsize') ///
			jitterseed(1406) scheme(sj)
		
		/*
		local num_block : word count `block_lv'
		forvalues i = 1/`num_block' {
			forvalues j = 1/`num_block' {
				if (`i' == `j') {
					tempname hist`j'
					local hist_lv : word `j' of `block_lv'
					quietly tabulate `hist_lv' if `__touse__'
					if (r(r) > 10) {
						local type ""
						local freq ""
					}
					else {
						local type "discrete"
						local freq "frequency"
					}
					if (`i' == 1) {
						local xlabel "xlabel(none)"
						local ylabel ""
						local xscale ""
						local yscale ""
					}
					else if (`i' == `num_block') {
						local xlabel ""
						local ylabel ""
						local xscale ""
						local yscale "yscale(alt)"
					}
					else {
						local xlabel "xlabel(none)"
						local ylabel "ylabel(none)"
						local xscale ""
						local yscale ""
					}
					quietly histogram `hist_lv' if `__touse__', `type' name(`hist`j'') ///
						ytitle("") xtitle("") `xlabel' `ylabel' `xscale' `yscale' `freq' ///
						plotregion(lcolor(black) lwidth(thin)) ///
						title(`hist_lv', ring(0)) nodraw scheme(sj)
					local toplot "`toplot' `hist`j''"
				}
				else if (`i' < `j') {
					tempname scatter`i'`j'
					tempvar empty
					quietly generate `empty' = . if `__touse__'
					local sc_x : word `j' of `block_lv'
					local sc_y : word `i' of `block_lv'
					quietly correlate `sc_y' `sc_x' if `__touse__'
					local corr_todisp = string(r(rho), "%9.4g")
					local corr_todisp "r = `corr_todisp'"
					local used = r(N)
					quietly count if `__touse__'
					local size = r(N)
					local N_todisp = string(`used'/`size'*100, "%9.2g")
					local N_todisp "N = `used' (`N_todisp'%)"
					twoway scatter `empty' `empty' if `__touse__', legend(off) ///
						ytitle("") xtitle("") xlabel(none) ylabel(none) ///
						xscale(range(0 2)) yscale(range(0 3)) ///
						text(1.75 1 "`corr_todisp'", size(medium)) ///
						text(1.25 1 "`N_todisp'", size(medium)) ///
						plotregion(lcolor(black) lwidth(thin)) ///
						name(`scatter`i'`j'') nodraw scheme(sj)
					local toplot "`toplot' `scatter`i'`j''"
				}
				else {
					tempname scatter`i'`j'
					local sc_x : word `j' of `block_lv'
					local sc_y : word `i' of `block_lv'
					if ((`i' > 1) & (`i' < `num_block')) {
						local xlabel "xlabel(none)"
						local ylabel ""
						local xscale ""
						local yscale ""
					}
					else if ((`j' == 1) & (`i' == `num_block')) {
						local xlabel ""
						local ylabel ""
						local xscale ""
						local yscale ""
					}
					else if ((`i' > 1) & (`i' == `num_block')) {
						local xlabel ""
						local ylabel "ylabel(none)"
						local xscale ""
						local yscale ""
					}
					else {
						local xlabel "xlabel(none)"
						local ylabel "ylabel(none)"
						local xscale ""
						local yscale ""
					}
					twoway (scatter `sc_y' `sc_x' if `__touse__', jitter(`jsize') ///
						ylab(#6, grid) xlab(#6, grid) msymbol(oh) jitterseed(1406)) ///
						(lfit `sc_y' `sc_x', lpattern(solid)), legend(off) ///
						ytitle("") xtitle("") `xlabel' `ylabel' `xscale' `yscale' ///
						plotregion(lcolor(black) lwidth(thin)) ///
						name(`scatter`i'`j'') nodraw scheme(sj)
					local toplot "`toplot' `scatter`i'`j''"
				}
			}
		}
		graph combine `toplot', imargin(vsmall) ///
			graphregion(margin(l=22 r=22)) title(`stats') scheme(sj)
		*/
		
		/* Clean up */
		if ("`missing'" != "") {
			mata: st_store(., tokens("`: list uniq allindicators'"), "`__touse__'", ///
				`original_data')
			// restore the original storage types [[SV 11Dec2026]]
			local k_ot = 1
			foreach var of local origvars {
			  local ot : word `k_ot' of `origtypes'
			  capture quietly recast `ot' `var'
			  local ++k_ot
			}
		}
	}
	
	if ("`scores'" != "") {
		if (!`isstruct') {
			display as error "the fitted plssem model includes only the measurement part"
			exit
		}
		
		graph matrix `e(lvs)' if `__touse__', half title("PLS-SEM scores") ///
			maxes(ylab(#6, grid) xlab(#6, grid)) msymbol(Oh) scheme(sj)
	}

	if ("`crossloadings'" != "") {
		tempname loads
		matrix `loads' = e(loadings)
		local num_ind = rowsof(`loads')
		local num_lv = colsof(`loads')
		tempname xload C
		matrix `xload' = J(`num_ind', `num_lv', .)
		matrix rownames `xload' = `e(mvs)'
		matrix colnames `xload' = `e(lvs)'
		local j = 1
		local last = `num_ind' + 1
		foreach var in `e(lvs)' {
			quietly correlate `var' `e(mvs)' if `__touse__'
			matrix `C' = r(C)
			matrix `xload'[1, `j'] = `C'[2..`last', 1]
			local ++j
		}
		mktable, matrix(`xload') digits(4) firstcolname("") ///
			title("Cross loadings") firstcolwidth(12) colwidth(9) ///
			hlines(`num_ind') novlines corr
		
		preserve
		quietly drop _all
		quietly svmat double `xload', names("lv")
		quietly generate indicator = .
		quietly generate block = ""
		quietly generate order = .
		local i 1
		local j 1
		foreach ind in `e(mvs)' {
			quietly replace indicator = `i' in `i'
			quietly replace order = `i' if indicator == `i'
			foreach var in `e(lvs)' {
				if (!missing(`loads'[`i', `j'])) {
					local lv_nm : word `j' of `e(lvs)'
					quietly replace block = "`var'" in `i'
				}
				local ++j
			}
			local lblbar "`lblbar' `i' `ind'"
			local j 1
			local ++i
		}
		quietly generate id = _n
		quietly reshape long lv, i(id) j(latent) string
		local i 1
		foreach var in `e(lvs)' {
			quietly replace latent = "`var'" if latent == "`i'"
			quietly clonevar lv`i' = lv
			quietly replace lv`i' = . if block != "`var'"
			quietly label variable lv`i' "`var'"
			local ++i
		}
		tempname minlv maxlv
		mata: st_numscalar("`minlv'", min(st_data(., "lv?")))
		mata: st_numscalar("`maxlv'", max(st_data(., "lv?")))
		if (`minlv' < -.5) {
			local yline_neg = "dash"
		}
		else {
			local yline_neg = "blank"
		}
		graph bar (asis) lv?, over(indicator, label(angle(90) labsize(small)) ///
			relabel(`lblbar') gap(0)) bargap(-90) by(block latent, imargin(tiny) ///
			note(""/*"Graphs by block and latent variable"*/) ///
			title("Cross loadings") legend(position(12)) iscale(*.885)) ///
			ylabel(``minlv'(.25)`maxlv'', labsize(small) nogrid) ///
			yline(0.5, lpattern(dash) lwidth(thin)) ///
			yline(-0.5, lpattern(`yline_neg') lwidth(thin)) ///
			yline(0, lpattern(solid) lwidth(thin)) legend(rows(1) ///
			region(style(none)) size(3) keygap(1) symxsize(5)) scheme(sj)
		restore
	}

	if ("`loadings'" != "") {
		tempname loads
		matrix `loads' = e(loadings)
		local num_ind = rowsof(`loads')
		local num_lv = colsof(`loads')
		mktable, matrix(`loads') digits(4) firstcolname("") ///
			title("Loadings") firstcolwidth(14) colwidth(14) ///
			hlines(`num_ind') novlines
		
		tempvar lv indicator
		quietly svmat double `loads', names(`lv')
		quietly generate `indicator' = .
		local i 1
		foreach ind in `e(mvs)' {
			quietly replace `indicator' = `i' in `i'
			local lblbar "`lblbar' `i' `ind'"
			local ++i
		}
		local i 1
		foreach var in `e(lvs)' {
			quietly label variable `lv'`i' "`var'"
			local ++i
		}
		tempname minlv maxlv
		mata: st_numscalar("`minlv'", min(st_data(., "`lv'?")))
		mata: st_numscalar("`maxlv'", max(st_data(., "`lv'?")))
		if (`minlv' < -.7) {
			local yline_neg = "dash"
		}
		else {
			local yline_neg = "blank"
		}
		graph bar (asis) `lv'?, over(`indicator', label(angle(90) labsize(small)) ///
			relabel(`lblbar') gap(*.3)) title("Loadings") nofill ///
			ylabel(``minlv'(.1)`maxlv'', labsize(small) nogrid) ///
			yline(0.7, lpattern(dash) lwidth(thin)) ///
			yline(-0.7, lpattern(`yline_neg') lwidth(thin)) ///
			yline(0, lpattern(solid) lwidth(thin)) legend(position(12) rows(1) ///
			region(style(none)) size(3) keygap(1) symxsize(5)) scheme(sj)
	}
	
	if ("`outerweights'" != "") {
		if (!`isstruct') {
			display as error "the fitted plssem model includes only the measurement part"
			exit
		}
		if (`israwsum') {
			display as error "the plssem model has been fitted using the rawsum option"
			exit
		}
	
		tempname ow
		matrix `ow' = e(ow_history)
		local niter = e(iterations)
		
		preserve
		
		tempvar iter lv
		quietly drop _all
		quietly svmat double `ow', names(eqcol)
		quietly generate `iter' = _n - 1
		capture quietly reshape long `e(mvs)', i(`iter') j(`lv') string
		if (_rc != 0) {
			display as error "some of the indicators have been used more than once; " _continue
			display as error "the outer weights diagram can't be displayed"
			restore
			exit
		}
		// here we use colors (s2gcolor) to emphasize differences
		twoway (line `e(mvs)' `iter', lpattern(solid)), ///
			by(`lv', legend(position(3)) title("Outer weights convergence") ///
			note("")) xtitle("Iteration") ytitle("Outer weights") xlabel(#`niter') ///
			legend(cols(1) size(vsmall)) scheme(sj) // scheme(s2gcolor)

		restore
	}

  /* Clean up */
  capture mata: cleanup(st_local("tempnamelist"))
end

program _plssemplot_diagram
	version 15.1
	// path diagrams of the inner model (structural part) and of the outer
	// model (latent variables and their indicators) [[SV 12Dec2026]]
	syntax , WHAT(string) [ STYle(string) ESTimates PValues STARs ///
		STARLevels(numlist >0 <1 max=3) DIGits(integer 3) ///
		PATHWidth NOPATHWidth NSDashed NONSDashed LEADingzero NOLEADingzero ///
		LABSize(string) ESTSize(string) LAYout(string) noCOMPact LVs(namelist) ///
		LVColor(string) LVLColor(string) MVColor(string) MVLColor(string) ///
		ARRowcolor(string) MONO ABBrev(integer 0) ///
		XSIZe(real -1) YSIZe(real -1) TItle(string asis) SUBtitle(string asis) ///
		NOTE(string asis) CAPtion(string asis) _DIAG * ]

	/* Checks */
	local props = e(properties)
	local struct "structural"
	local isstruct : list struct in props
	local ismi = inlist("`e(cmd)'", "plssem_mi", "plssemc_mi")
	if (`ismi') {
		capture confirm matrix e(adj_struct)
		local isstruct = (_rc == 0)
	}
	if ("`what'" == "inner" & !`isstruct') {
		display as error "the fitted plssem model includes only the measurement part"
		exit 198
	}
	if ("`style'" == "") local style "classic"
	if (!inlist("`style'", "classic", "smartpls")) {
		display as error "style() must be either 'classic' or 'smartpls'"
		exit 198
	}
	if ("`layout'" == "") local layout "lr"
	if (!inlist("`layout'", "lr", "tb")) {
		display as error "layout() must be either 'lr' or 'tb'"
		exit 198
	}
	foreach opt in pathwidth nsdashed leadingzero {
		if ("``opt''" != "" & "`no`opt''" != "") {
			display as error "options '`opt'' and 'no`opt'' cannot be specified together"
			exit 198
		}
	}
	if (`digits' < 0 | `digits' > 8) {
		display as error "digits() must be an integer between 0 and 8"
		exit 198
	}
	if (`abbrev' < 0) {
		display as error "abbrev() must be a nonnegative integer"
		exit 198
	}
	if ("`mono'" != "" & "`style'" != "smartpls") {
		display as text "note: option 'mono' has no effect with style(classic), which is already monochrome"
	}
	if ("`pvalues'`stars'" != "") local estimates "estimates"
	if ("`starlevels'" != "") local stars "stars"
	if ("`starlevels'" == "") local starlevels ".1 .05 .01"

	/* Style defaults; an explicit option always overrides them */
	local classic = ("`style'" == "classic")
	if ("`pathwidth'" != "") local pw = 1
	else if ("`nopathwidth'" != "") local pw = 0
	else local pw = (`classic' & "`estimates'" != "")
	if ("`nsdashed'" != "") local nsd = 1
	else if ("`nonsdashed'" != "") local nsd = 0
	else local nsd = (`classic' & "`estimates'" != "")
	if ("`leadingzero'" != "") local lz = 1
	else if ("`noleadingzero'" != "") local lz = 0
	else local lz = !`classic'

	/* Colours */
	if (`classic') {
		local lvfill "white"
		local lvline "black"
		local mvfill "white"
		local mvline "black"
		local arcol "black"
		local nscol "gs8"
	}
	else if ("`mono'" != "") {
		local lvfill "gs13"
		local lvline "gs3"
		local mvfill "gs15"
		local mvline "gs6"
		local arcol "gs5"
		local nscol "gs9"
	}
	else {
		local lvfill "190 218 246"
		local lvline "36 87 146"
		local mvfill "255 240 175"
		local mvline "184 145 16"
		local arcol "85 85 85"
		local nscol "gs9"
	}
	if ("`lvcolor'" != "") local lvfill "`lvcolor'"
	if ("`lvlcolor'" != "") local lvline "`lvlcolor'"
	if ("`mvcolor'" != "") local mvfill "`mvcolor'"
	if ("`mvlcolor'" != "") local mvline "`mvlcolor'"
	if ("`arrowcolor'" != "") local arcol "`arrowcolor'"
	foreach cl in lvfill lvline mvfill mvline arcol nscol {
		local _pp_`cl' `""``cl''""'
	}
	local _pp_txtcol `""black""'

	/* Inputs from e() */
	local lvs_all `"`e(lvs)'"'
	local nlv : word count `lvs_all'
	tempname A B M L W R2 MODE ST PV
	if (`isstruct') {
		matrix `A' = e(adj_struct)
		local _pp_A "`A'"
		capture confirm matrix e(pathcoef)
		if (!_rc) {
			matrix `B' = e(pathcoef)
			local _pp_B "`B'"
		}
		capture confirm matrix e(struct_table)
		if (!_rc) {
			matrix `ST' = e(struct_table)
			local _pp_ST "`ST'"
		}
	}
	matrix `M' = e(adj_meas)
	local _pp_M "`M'"
	// (matrix X = e(name) does not fail when e(name) does not exist)
	foreach mt in loadings outerweights rsquared {
		capture confirm matrix e(`mt')
		if (!_rc) {
			if ("`mt'" == "loadings") local tn "`L'"
			if ("`mt'" == "outerweights") local tn "`W'"
			if ("`mt'" == "rsquared") local tn "`R2'"
			matrix `tn' = e(`mt')
			local _pp_`=substr("`mt'", 1, 1)' "`tn'"
		}
	}
	local _pp_R2 "`_pp_r'"
	local _pp_L "`_pp_l'"
	local _pp_W "`_pp_o'"
	matrix `MODE' = J(`nlv', 1, 0)
	local formative `"`e(formative)'"'
	local k = 1
	foreach lv of local lvs_all {
		if (`: list lv in formative') matrix `MODE'[`k', 1] = 1
		local ++k
	}
	local _pp_mode "`MODE'"

	// p-values after the MI commands (e(pvalues), names "dependent:predictor")
	if (`ismi' & `isstruct') {
		matrix `PV' = J(`nlv', `nlv', .)
		capture confirm matrix e(pvalues)
		if (!_rc) {
			local pnames : colfullnames e(pvalues)
			local k = 1
			foreach nm of local pnames {
				gettoken dep rest : nm, parse(":")
				gettoken colon pred : rest, parse(":")
				local i : list posof "`pred'" in lvs_all
				local j : list posof "`dep'" in lvs_all
				if (`i' > 0 & `j' > 0) matrix `PV'[`i', `j'] = el(e(pvalues), 1, `k')
				local ++k
			}
		}
		local _pp_PV "`PV'"
	}

	/* Subset of latent variables */
	local _pp_sel ""
	if ("`lvs'" != "") {
		local lvs : list uniq lvs
		foreach lv of local lvs {
			local pos : list posof "`lv'" in lvs_all
			if (`pos' == 0) {
				display as error "`lv' is not a latent variable of the fitted model"
				exit 198
			}
			local _pp_sel "`_pp_sel' `pos'"
		}
		local _pp_sel : list sort _pp_sel
	}

	/* Other inputs for Mata */
	local _pp_what "`what'"
	local _pp_layout "`layout'"
	local _pp_compact = ("`compact'" != "nocompact")
	local _pp_style "`style'"
	local _pp_est "`estimates'"
	local _pp_showp "`pvalues'"
	local _pp_stars "`stars'"
	local _pp_starlev "`starlevels'"
	local _pp_digits "`digits'"
	local _pp_pw "`pw'"
	local _pp_nsd "`nsd'"
	local _pp_lz "`lz'"
	local _pp_lvs `"`lvs_all'"'
	local _pp_mvs `"`e(mvs)'"'
	local _pp_abbrev "`abbrev'"
	local _pp_labsize "`labsize'"
	local _pp_estsize "`estsize'"
	local _pp_xsize = cond(`xsize' > 0, "`xsize'", "")
	local _pp_ysize = cond(`ysize' > 0, "`ysize'", "")

	/* Notes and titles */
	local mynote ""
	if (`ismi' & "`estimates'" != "") {
		local mynote "R-squared values are not available after `e(cmd)'"
	}
	local tnote ""
	local extra = 0
	if (`"`title'"' != "") {
		local tnote `"`tnote' title(`title')"'
		local extra = `extra' + .55
	}
	if (`"`subtitle'"' != "") {
		local tnote `"`tnote' subtitle(`subtitle')"'
		local extra = `extra' + .4
	}
	if (`"`note'"' != "") {
		local tnote `"`tnote' note(`note')"'
		local extra = `extra' + .35
	}
	if (`"`caption'"' != "") {
		local tnote `"`tnote' caption(`caption')"'
		local extra = `extra' + .35
	}

	preserve
	quietly drop _all
	// the stars note needs to know whether p-values are available: the Mata
	// code reports it in _pp_nopv
	if ("`stars'" != "" & `"`note'"' == "") local extra = `extra' + .35
	local _pp_extra "`extra'"
	capture noisily mata: plssem_plot_main()
	if (_rc) {
		local rc = _rc
		capture scalar drop _pp_lscale _pp_escale
		restore
		exit `rc'
	}
	capture scalar drop _pp_lscale _pp_escale
	if ("`_pp_nopv'" == "1" & "`pvalues'`stars'" != "") {
		display as text "note: p-values are not available for these estimates; " _continue
		display as text "options 'pvalues' and 'stars' ignored"
		local stars ""
	}
	if ("`_pp_nopv'" == "1" & ("`nsdashed'" != "")) {
		display as text "note: p-values are not available for these estimates; option 'nsdashed' ignored"
	}
	if ("`stars'" != "") {
		// thresholds in decreasing order: * for the largest
		local sl ""
		foreach lev of local starlevels {
			local sl "`sl' `lev'"
		}
		mata: st_local("sl", invtokens(strofreal(sort(strtoreal(tokens(st_local("sl")))', -1)', "%9.0g")))
		local st "*"
		local snote ""
		foreach lev of local sl {
			local levf = subinstr(string(`lev', "%9.0g"), "0.", ".", 1)
			if (`lz') local levf = string(`lev', "%9.0g")
			if (`lz' & substr("`levf'", 1, 1) == ".") local levf "0`levf'"
			local snote "`snote'`st' p < `levf'   "
			local st "`st'*"
		}
		local snote = strtrim("`snote'")
	}
	if ("`stars'" != "" & `"`note'"' == "") {
		local tnote `"`tnote' note("`snote'", size(vsmall))"'
	}
	else if ("`stars'" != "" & `"`caption'"' == "") {
		local tnote `"`tnote' caption("`snote'", size(vsmall))"'
	}
	if ("`mynote'" != "") display as text "note: `mynote'"
	if ("`_pp_warn'" == "1") {
		display as text "note: the requested text sizes could not be matched exactly"
	}
	if (`_pp_inch' < .06) {
		display as text "note: the diagram is very large and the text is small; " _continue
		display as text "consider the lvs() option to draw only some constructs"
	}
	if ("`_diag'" != "") {
		display as text "diagnostics: shape overlaps = `_pp_d_shape', label overlaps = `_pp_d_label', " _continue
		display as text "arrows through shapes = `_pp_d_seg', crossings = `_pp_d_cross'"
		global PLSSEMPLOT_DIAG "`_pp_d_shape' `_pp_d_label' `_pp_d_seg' `_pp_d_cross'"
	}
	twoway `_pp_layers', `_pp_gopts' `tnote' `options'
	restore
end
