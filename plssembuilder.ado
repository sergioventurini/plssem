*!plssembuilder version 0.2.1
*!Written 19Dec2026
*!Written by Sergio Venturini and Mehmet Mehmetoglu
*!The following code is distributed under GNU General Public License version 3 (GPL-3)

program plssembuilder, rclass
	version 15.1
	syntax [using/] [, LAST noBROWse BROWser(string) noWAIT SESSion(string) ///
		TIMEout(real 0) ESTimate(string) noRUN ]

	/* Options:
	   --------
		 using filename       --> opens the builder with a model saved by it
		 last                 --> opens the builder with the model of the last
		                          plssem/plssemc estimation
		 nobrowse             --> writes the page without opening it (no waiting)
		 browser(name)        --> opens the page with this browser instead of the
		                          default one
		 nowait               --> opens the page without waiting for Estimate
		 session(sessionid)   --> waits for the next Estimate of that page (the
		                          link "Wait for the next estimation")
		 timeout(#)           --> stops waiting after # seconds (default: no limit)
		 estimate(filename)   --> estimates a model saved by the builder
		 norun                --> with estimate(): writes the command, does not run it
	*/

	local nsel = (`"`using'"' != "") + ("`last'" != "") + (`"`session'"' != "") + (`"`estimate'"' != "")
	if (`nsel' > 1) {
		display as error "specify only one of using, last, session() and estimate()"
		exit 198
	}
	if (`"`estimate'"' == "" & "`run'" != "") {
		display as error "option norun goes with estimate()"
		exit 198
	}
	if ((`"`session'"' != "" | `"`estimate'"' != "") & ("`browse'`wait'" != "" | `"`browser'"' != "")) {
		display as error "options nobrowse, browser() and nowait go with opening the builder"
		exit 198
	}
	if (`timeout' < 0) {
		display as error "timeout() must be a nonnegative number of seconds"
		exit 198
	}
	if (c(k) == 0) {
		display as error "no variables in memory: load the dataset to analyse first"
		exit 111
	}
	// links, the browser and waiting only in the interactive Stata window
	local gui = (c(mode) != "batch" & c(console) != "console")

	/* ---- estimate(): a saved model -------------------------------------- */
	if (`"`estimate'"' != "") {
		confirm file `"`estimate'"'
		if ("`run'" != "") _pb_run `"`estimate'"', norun
		else _pb_run `"`estimate'"'
		return add
		return local jsonfile `"`estimate'"'
		exit
	}

	/* ---- session(): wait for the next Estimate of an open page ----------- */
	if (`"`session'"' != "") {
		if (!regexm(`"`session'"', "^[A-Za-z0-9_]+$")) {
			display as error "session(): invalid session id"
			exit 198
		}
		_pb_wait `session', timeout(`timeout') gui(`gui')
		return add
		exit
	}

	/* ---- the page: template + variables + session id (+ model) ---------- */
	// the template: on the ado-path (installed with the package, next to the
	// ado-file), else next to plssembuilder.ado or in ../builder (sources)
	local tmpl ""
	capture findfile plssembuilder.html
	if (!_rc) local tmpl `"`r(fn)'"'
	else {
		capture findfile plssembuilder.ado
		if (!_rc) {
			local adodir = substr(`"`r(fn)'"', 1, strlen(`"`r(fn)'"') - strlen("plssembuilder.ado") - 1)
			foreach f in `"`adodir'/plssembuilder.html"' `"`adodir'/../builder/plssembuilder.html"' {
				capture confirm file `"`f'"'
				if (!_rc & `"`tmpl'"' == "") local tmpl `"`f'"'
			}
		}
	}
	if (`"`tmpl'"' == "") {
		display as error "the page template plssembuilder.html was not found on the ado-path" ///
			" nor next to plssembuilder.ado: reinstall plssem"
		exit 601
	}
	local json ""
	local missing ""
	local nnotes = 0
	if (`"`using'"' != "") {
		mata: pb_check(st_local("using"))
		if ("`missing'" != "") {
			local ++nnotes
			local note`nnotes' "variables not in the data in memory (flagged in the builder): `missing'"
		}
	}
	if ("`last'" != "") {
		if (!inlist("`e(cmd)'", "plssem", "plssemc")) {
			display as error "last: the last estimation was not done with plssem or plssemc" ///
				cond("`e(cmd)'" != "", " (e(cmd) is `e(cmd)')", "")
			exit 301
		}
		_pb_lastopts
		if (`"`o_ifin'"' != "") {
			local ++nnotes
			local note`nnotes' `"the if/in qualifiers of the last estimation (`o_ifin') are not part of the model"'
		}
		mata: pb_last()
	}

	/* Session id: date and time, made unique in c(tmpdir) */
	local session = string(date(c(current_date), "DMY"), "%tdCCYYNNDD") + "_" + ///
		subinstr(c(current_time), ":", "", .)
	local base `session'
	local j = 1
	mata: st_local("page", pathjoin(st_global("c(tmpdir)"), "plssembuilder_" + st_local("session") + ".html"))
	capture confirm new file `"`page'"'
	while (_rc) {
		local ++j
		local session `base'_`j'
		mata: st_local("page", pathjoin(st_global("c(tmpdir)"), "plssembuilder_" + st_local("session") + ".html"))
		capture confirm new file `"`page'"'
	}
	mata: st_local("dataset", pathrmsuffix(pathbasename(st_global("c(filename)"))))
	if (`"`dataset'"' == "") local dataset "untitled"
	mata: pb_writepage(st_local("tmpl"), st_local("page"), st_local("session"), ///
		st_local("dataset"), st_local("json"))

	/* Open it; the page as a file:// URL (forward slashes, spaces encoded) */
	mata: st_local("url", subinstr(subinstr(st_local("page"), char(92), "/"), " ", "%20"))
	if (substr(`"`url'"', 1, 1) != "/") local url "/`url'"
	local url "file://`url'"
	local opened = 0
	if ("`browse'" == "" & `gui') {
		if (`"`browser'"' != "") {
			if (c(os) == "MacOSX") shell open -a "`browser'" "`page'"
			else if (c(os) == "Windows") winexec "`browser'" "`page'"
			else shell "`browser'" "`page'" &
		}
		else {
			capture view browse "`url'"
			if (_rc) {
				// fall back to the system's opener
				if (c(os) == "MacOSX") shell open "`page'"
				else if (c(os) == "Windows") winexec cmd /c start "" "`page'"
				else shell xdg-open "`page'" &
			}
		}
		local opened = 1
	}

	/* Notes and instructions */
	display
	forvalues i = 1/`nnotes' {
		display as txt `"{p 0 2 2}Note: `note`i''{p_end}"'
	}
	if (`opened') display as txt "The model builder is open in your browser " ///
		`"({browse "`url'":page})."'
	else display as txt "Model builder page: " as res `"`page'"'
	if (`opened' & "`wait'" == "") {
		_pb_wait `session', timeout(`timeout') gui(`gui')
		return add
	}
	else if (`gui') {
		display as txt `"{p 0 0 2}Draw the model, click {bf:Estimate} in the page, then: "' ///
			`"{stata plssembuilder, session(`session'):Wait for the estimation}{p_end}"'
	}
	else display as txt `"{p 0 0 2}Draw the model, click {bf:Estimate} in the page, then type:"' ///
		`" plssembuilder, session(`session'){p_end}"'
	return local page `"`page'"'
	return local session `"`session'"'
end

// waits for the next Estimate of page `session': the request file
// plssem_<session>_estimate.json (or a copy renamed by the browser) in the
// Downloads folder or in the working directory; then estimates the model
program _pb_wait, rclass
	syntax anything(name=session) [, timeout(real 0) gui(integer 1) ]
	local home : env HOME
	local uprof : env USERPROFILE
	if (c(os) == "Windows") local dl `"`uprof'\Downloads"'
	else local dl `"`home'/Downloads"'
	local dirs = `"`dl'"' + char(9) + c(pwd)
	local link `"{stata plssembuilder, session(`session'):Wait for the next estimation}"'
	if (c(os) == "MacOSX") local brk "Break (Cmd+. or the Break button in the toolbar)"
	else if (c(os) == "Windows") local brk "Break (Ctrl+Pause/Break or the Break button in the toolbar)"
	else local brk "Break (the Break button in the toolbar)"
	display as txt "{p 0 0 2}Waiting for the builder: draw the model and click {bf:Estimate} (Cmd/Ctrl+E)" ///
		" in the page.{p_end}"
	display as txt "{p 0 0 2}To stop waiting, click {bf:Stop} in the page or press `brk'.{p_end}"
	tempfile req
	local t0 = clock(c(current_date) + " " + c(current_time), "DMY hms")
	local found = 0
	while (!`found') {
		mata: pb_takeest(st_local("session"), st_local("dirs"), st_local("req"))
		if (`found') continue, break
		if (`timeout' > 0) {
			if (clock(c(current_date) + " " + c(current_time), "DMY hms") - `t0' >= 1000*`timeout') {
				display as txt "{p 0 0 2}No estimation request after `timeout' seconds: stopped waiting.{p_end}"
				if (`gui') display as txt `"{p 2 2 2}`link'{p_end}"'
				exit
			}
		}
		capture sleep 500
		if (_rc == 1) {
			display as txt "{p 0 0 2}Stopped waiting for the builder.{p_end}"
			if (`gui') display as txt `"{p 2 2 2}`link'{p_end}"'
			exit
		}
	}
	// a stop request (checked here, not in the library, so that it works also when
	// an older version of the Mata library is still in memory)
	mata: st_local("isstop", strofreal(regexm(stsem_readbytes(st_local("req")), ///
		char(34) + "request" + char(34) + " *: *" + char(34) + "stop" + char(34))))
	if (`isstop') {
		display as txt "{p 0 0 2}The builder session was stopped from the page.{p_end}"
		exit
	}
	capture noisily _pb_run `"`req'"'
	local rc = _rc
	return add
	display
	if (`gui') display as txt `"{p 0 0 2}`link'{p_end}"'
	else display as txt `"{p 0 0 2}to estimate again, click Estimate in the page and type: plssembuilder, session(`session'){p_end}"'
	if (`rc') exit `rc'
end

// model file -> command -> temporary do-file -> run (unless norun)
program _pb_run, rclass
	syntax anything(name=jsonfile) [, noRUN ]
	local jsonfile `jsonfile'

	/* Read, validate and translate (plssem_builder.mata) */
	mata: pb_load(st_local("jsonfile"))

	/* The extra options must be an option list for Stata's own parser */
	if (`"`extra'"' != "") {
		local 0 `", `extra'"'
		capture syntax [, *]
		if (_rc) {
			display as error `"plssembuilder: the extra options of the model are not a valid option list: `extra'"'
			exit 198
		}
	}

	/* Temporary do-file, one block per line */
	local j = 1
	mata: st_local("dofile", pathjoin(st_global("c(tmpdir)"), "plssembuilder_" + ///
		st_local("session") + "_1.do"))
	capture confirm new file `"`dofile'"'
	while (_rc) {
		local ++j
		mata: st_local("dofile", pathjoin(st_global("c(tmpdir)"), "plssembuilder_" + ///
			st_local("session") + "_" + st_local("j") + ".do"))
		capture confirm new file `"`dofile'"'
	}
	mata: pb_dolines(st_local("cmd"))
	tempname fh
	file open `fh' using `"`dofile'"', write text
	file write `fh' `"* `cmdname' command written by plssembuilder (`c(current_date)', `c(current_time)')"' _n
	forvalues i = 1/`nnotes' {
		file write `fh' `"* note: `note`i''"' _n
	}
	file write `fh' _n
	forvalues i = 1/`nlines' {
		file write `fh' `"`line`i''"' _n
	}
	file close `fh'

	/* Notes, then the command (echoed by do) */
	if (`nnotes' > 0) {
		display
		display as txt "Notes:"
		forvalues i = 1/`nnotes' {
			display as txt `"{p 2 4 2}- `note`i''{p_end}"'
		}
	}
	if ("`run'" != "") {
		display
		display as txt "`cmdname' command:"
		display as res `"{p 2 4 2}`cmd'{p_end}"'
	}
	else {
		display
		do `"`dofile'"'
	}

	return local lvs `"`lvs'"'
	return local session `"`session'"'
	return local dofile `"`dofile'"'
	return local cmd `"`cmd'"'
end

// options of the last estimation (e(cmdline)), parsed with plssem's syntax;
// returned to the caller in locals o_* and g_*
program _pb_lastopts
	version 15.1
	local cl `"`e(cmdline)'"'
	gettoken ecmd cl : cl
	local 0 `"`cl'"'
	syntax anything(name=blocks) [if] [in], ///
		[ STRuctural(string) Wscheme(string) BINary(string) ///
		Boot(string) Seed(string) Tol(real 1e-7) ///
		MAXiter(integer 100) MISsing(string) k(string) ///
		INIT(string) DIGits(integer 3) noHEADer noMEAStable noDISCRIMtable ///
		noSTRUCTtable LOADPval STATs GRoup(string) CORRelate(string) RAWsum ///
		noSCale CONVcrit(string) ORDinal(string) ROBust(string) noCLeanup noEXCELlink ]

	if (strpos(`"`structural'"', "*")) {
		display as error "last: the last estimation has interaction terms, which plssembuilder" ///
			" does not support yet"
		exit 198
	}
	c_local o_ifin = strtrim(`"`if' `in'"')
	foreach o in wscheme binary boot seed tol maxiter missing k init digits header ///
		meastable discrimtable structtable loadpval stats rawsum scale convcrit ///
		ordinal robust excellink {
		c_local o_`o' `"``o''"'
	}
	// options with no box in the builder go to the extra options
	local extra ""
	if (`"`correlate'"' != "") local extra `"correlate(`correlate')"'
	if ("`cleanup'" != "") local extra `"`extra' nocleanup"'
	c_local o_extra = strtrim(`"`extra'"')
	c_local o_group `"`group'"'
	if (`"`group'"' != "") {
		gettoken gvar gsub : group, parse(",")
		local 0 `"`gsub'"'
		syntax [, method(string) reps(string) groupseed(string) alpha(string) plot unequal ]
		c_local g_var = strtrim(`"`gvar'"')
		foreach o in method reps groupseed alpha plot unequal {
			c_local g_`o' `"``o''"'
		}
	}
end
