*!plssem2excel version 0.1.0
*!Written 18Dec2026
*!Written by Sergio Venturini and Mehmet Mehmetoglu
*!The following code is distributed under GNU General Public License version 3 (GPL-3)

program plssem2excel, rclass
  version 15.1
  syntax [using/] [, REPlace MODify STATs SCOres BOOTstrap ID(varname) ///
    noPICture PLOTOPtions(string asis) DIGits(integer -1) Level(real -1) ///
    DIALog RESULTSid(string) SHOWLINK noHEADer noMEAStable noSTRUCTtable ]

  /* Options:
     --------
     replace                    --> overwrite the workbook
     modify                     --> write into an existing workbook, replacing
                                    only the sheets written by this command
     stats                      --> add the 'Statistics' sheet
     scores                     --> add the 'Scores' sheet
     bootstrap                  --> add the 'Bootstrap' sheet
     id(varname)                --> identifier for the 'Scores' sheet (default
                                    the observation number)
     nopicture                  --> no path diagram on the 'Summary' sheet
     plotoptions(string)        --> options passed to plssemplot
     digits(integer)            --> number of decimals (default the estimation's
                                    digits(), else 3)
     level(real)                --> confidence level for the bootstrap
                                    percentile intervals (default c(level))
     dialog                     --> choose the file with the "Save as" window
     resultsid(string)          --> identifier of the results to export (used
                                    by the link printed by the estimation
                                    commands; undocumented)
     showlink                   --> print the link to export the results
                                    (called by the estimation commands;
                                    undocumented, with noheader, nomeastable and
                                    nostructtable)
  */

  /* Link printed at the bottom of the estimation output */
  if ("`showlink'" != "") {
    ShowLink, `header' `meastable' `structtable'
    exit
  }

  /* Results in memory */
  local cmd "`e(cmd)'"
  if ("`cmd'" == "") {
    error 301
  }
  if (!inlist("`cmd'", "plssem", "plssemc", "plssem_mi", "plssemc_mi")) {
    display as error "plssem2excel works only after plssem, plssemc, plssemmat, " _continue
    display as error "plssemcmat, plssem_mi or plssemc_mi"
    exit 301
  }
  capture confirm matrix e(adj_meas)
  if (_rc) {
    display as error "the results in memory are incomplete (e(adj_meas) not found); " _continue
    display as error "re-run the estimation"
    exit 301
  }
  if (`"`resultsid'"' != "") {
    if (`"`resultsid'"' != `"`e(plssem_id)'"') {
      display as error "these results are no longer in memory; re-run the " _continue
      display as error "estimation and click the new link"
      exit 301
    }
  }
  local ismi = inlist("`cmd'", "plssem_mi", "plssemc_mi")
  local cmdname "`cmd'"
  if ("`e(cmd2)'" != "") {
    local cmdname "`e(cmd2)'"
  }
  local cmdline `"`e(cmdline)'"'
  if (`ismi') {
    local isboot = ("`e(method)'" != "miboot")
  }
  else {
    local isboot = ("`e(vce)'" == "bootstrap")
  }
  local hasstruct = 0
  capture confirm matrix e(adj_struct)
  if (!_rc) {
    mata: st_local("hasstruct", strofreal(sum(st_matrix("e(adj_struct)")) > 0))
  }

  /* File name */
  if ("`dialog'" != "") {
    if (("`c(mode)'" == "batch") | ("`c(console)'" != "")) {
      display as error "option dialog requires Stata's graphical interface"
      exit 198
    }
    if (`"`using'"' != "") {
      display as error "using and option dialog cannot be combined"
      exit 198
    }
    // the macOS "Save as" window adds the pattern to the description itself
    local filter = cond("`c(os)'" == "MacOSX", "Excel workbook", "Excel workbook (*.xlsx)")
    capture window fsave PLSSEM2EXCEL_FILE "Export results to Excel" ///
      "`filter'|*.xlsx" xlsx
    local using `"$PLSSEM2EXCEL_FILE"'
    macro drop PLSSEM2EXCEL_FILE
    if (`"`using'"' == "") {
      exit
    }
    // the "Save as" window has already asked whether to overwrite the file
    if ("`modify'" == "") {
      local replace "replace"
    }
  }
  else if (`"`using'"' == "") {
    display as error "using required (or specify option dialog)"
    exit 100
  }
  if (("`replace'" != "") & ("`modify'" != "")) {
    display as error "options replace and modify cannot be combined"
    exit 198
  }
  mata: st_local("sfx", strlower(pathsuffix(st_local("using"))))
  if ("`sfx'" == "") {
    local using `"`using'.xlsx"'
  }
  else if ("`sfx'" == ".xls") {
    display as error ".xls files (Excel 97-2003) are not supported; use .xlsx"
    exit 198
  }
  else if ("`sfx'" != ".xlsx") {
    display as error "the file must have the .xlsx extension"
    exit 198
  }
  mata: st_local("using", (pathisabs(st_local("using")) ? st_local("using") : ///
    pathjoin(pwd(), st_local("using"))))
  capture confirm file `"`using'"'
  local fexists = !_rc
  if (`fexists' & ("`replace'`modify'" == "")) {
    display as error `"file `using' already exists"'
    exit 602
  }

  /* Digits and level */
  if (`digits' == -1) {
    local digits = 3
    if (regexm(`"`cmdline'"', "[ ,]dig(its|it|i)?\(([0-9]+)\)")) {
      local digits = regexs(2)
    }
  }
  if ((`digits' < 0) | (`digits' > 15)) {
    display as error "digits() must be an integer between 0 and 15"
    exit 198
  }
  if (`level' == -1) {
    local level = cond(`ismi', e(level), c(level))
  }
  else if (`ismi') {
    if (`level' != e(level)) {
      display as text "note: level() ignored after `cmd': the stored " ///
        e(level) "% intervals are exported (replay `cmd' with level() to change them)"
    }
    local level = e(level)
  }
  if ((`level' < 10) | (`level' > 99.99)) {
    display as error "level() must be between 10 and 99.99"
    exit 198
  }
  local seed ""
  if (!`ismi') {
    if (regexm(`"`cmdline'"', "[ ,]s(eed|ee|e)?\(([0-9]+)\)")) {
      local seed = regexs(2)
    }
  }
  local isgroup = regexm(`"`cmdline'"', "[ ,]gr(oup|ou|o)?\(")

  /* Sheets */
  local sheets "Summary Measurement"
  if (`hasstruct') {
    local sheets "`sheets' Structural"
  }
  if ("`stats'" != "") {
    local sheets "`sheets' Statistics"
  }
  if ("`scores'" != "") {
    local sheets "`sheets' Scores"
  }
  else if ("`id'" != "") {
    display as error "option id() requires option scores"
    exit 198
  }
  if ("`bootstrap'" != "") {
    local sheets "`sheets' Bootstrap"
    capture confirm matrix e(loadings_breps)
    if (_rc) {
      if (`ismi') {
        display as error "no bootstrap replicates are stored after `cmd' with " _continue
        display as error "method(miboot); use method(bootmi) or method(wbootmi)"
      }
      else {
        display as error "no bootstrap replicates are stored: the model was " _continue
        display as error "not fitted with the boot() option"
      }
      exit 198
    }
    mata: st_local("bnr", strofreal(rows(st_matrix("e(loadings_breps)"))))
    mata: st_local("bnc", strofreal(1 + cols(st_matrix("e(loadings_breps)")) + ///
      cols(st_matrix("e(ow_breps)")) + sum(st_matrix("e(adj_struct)")) + ///
      (rows(st_matrix("e(boot_w)")) > 0)))
    if ((`bnr' + 10 > 1048576) | (`bnc' + 2 > 16384)) {
      display as error "the Bootstrap sheet would exceed Excel's limits " _continue
      display as error "(1,048,576 rows, 16,384 columns): `bnr' rows, `bnc' columns"
      exit 198
    }
    if (`bnr'*`bnc' > 1e6) {
      display as text "note: the Bootstrap sheet has `bnr' x `bnc' cells; " _continue
      display as text "writing it may take a while"
    }
  }

  /* Statistics */
  if ("`stats'" != "") {
    tempname m_stats
    capture confirm matrix e(indstats)
    if (!_rc) {
      matrix `m_stats' = e(indstats)
      local statsnote "Indicators' descriptive statistics as stored by `cmdname' (stats option)"
    }
    else {
      local mvs "`e(mvs)'"
      local mvs : list uniq mvs
      local nmv : word count `mvs'
      matrix `m_stats' = J(`nmv', 7, .)
      local k = 1
      local nomv ""
      foreach v of local mvs {
        capture confirm numeric variable `v'
        if (!_rc) {
          quietly summarize `v' if e(sample), detail
          matrix `m_stats'[`k', 1] = (r(mean), r(sd), r(p50), r(min), r(max), r(N))
          quietly count if e(sample) & missing(`v')
          matrix `m_stats'[`k', 7] = r(N)
        }
        else {
          local nomv "`nomv' `v'"
        }
        local ++k
      }
      matrix rownames `m_stats' = `mvs'
      local statsnote "Indicators' descriptive statistics computed on the estimation sample"
      if ("`nomv'" != "") {
        local statsnote "`statsnote'; not in the data (e.g. product indicators):`nomv'"
      }
    }
  }

  /* Scores */
  if ("`scores'" != "") {
    local lvs "`e(lvs)'"
    capture confirm numeric variable `lvs'
    if (_rc) {
      display as error "the latent variable scores (variables `lvs') are not in the data"
      exit 111
    }
    if ("`e(datasignature)'" != "") {
      capture checkestimationsample
      if (_rc) {
        display as error "the data have changed since the estimation; " _continue
        display as error "re-run the estimation before exporting the scores"
        exit 459
      }
    }
    tempvar touse
    quietly generate byte `touse' = e(sample)
    local idvar "`id'"
    if (`ismi') {
      local scoresnote "Latent variable scores averaged over the imputations (as stored by `cmd'), one row per observation of the estimation sample"
    }
    else {
      local scoresnote "Latent variable scores, one row per observation of the estimation sample"
    }
    if ("`id'" == "") {
      local scoresnote "`scoresnote'; Observation = observation number in the data"
    }
  }

  /* Diagnostics computed by estat (they do not change e(), see the tests) */
  if (!`ismi') {
    tempname m_htmt m_htmt2 m_f2 m_fit m_dist
    Rclear
    capture quietly estat htmt
    capture confirm matrix r(htmt)
    if (!_rc) {
      matrix `m_htmt' = r(htmt)
      capture matrix `m_htmt2' = r(htmt2)
      if (_rc) local m_htmt2 ""
    }
    else {
      local m_htmt ""
      local m_htmt2 ""
      local htmtnote "estat htmt did not return results (it needs at least two reflective constructs)"
    }
    if (`hasstruct') {
      Rclear
      capture quietly estat f2
      capture confirm matrix r(f2)
      if (!_rc) {
        matrix `m_f2' = r(f2)
      }
      else {
        local m_f2 ""
        local f2note "estat f2 did not return results"
      }
    }
    else {
      local m_f2 ""
    }
    Rclear
    capture quietly estat fit
    capture confirm matrix r(fit)
    if (!_rc) {
      matrix `m_fit' = r(fit)
      capture matrix `m_dist' = r(dist)
      if (_rc) local m_dist ""
    }
    else {
      local m_fit ""
      local m_dist ""
      local fitnote "SRMR and the other fit measures of estat fit are not available for this model"
    }
  }

  /* Path diagram */
  local picfile ""
  local picnote ""
  if ("`picture'" == "") {
    tempfile picbase
    local picfile "`picbase'.png"
    tempname gname
    local pv ""
    if (`isboot' | ("`cmd'" == "plssem")) {
      local pv "stars"
    }
    local picopts `"`pv' `plotoptions'"'
    local picopts : list clean picopts
    // plssemplot holds and restores e(), which changes the order in which
    // the results are listed (and drops e(_estimates_name)): EOrder puts
    // them back as they were
    mata: plssem_xl_esave()
    capture quietly plssemplot, outermodel estimates `picopts' ///
      name(`gname', replace)
    if (_rc & ("`pv'" != "")) {
      local picopts `"`plotoptions'"'
      capture quietly plssemplot, outermodel estimates `picopts' ///
        name(`gname', replace)
    }
    local rc = _rc
    if (`rc') {
      local picnote "plssemplot failed (error `rc')"
      local picfile ""
    }
    else {
      capture quietly graph export `"`picfile'"', name(`gname') as(png) width(2400) replace
      local rc = _rc
      if (`rc') {
        local picnote "graph export failed (error `rc')"
        local picfile ""
      }
    }
    capture graph drop `gname'
    EOrder
  }

  /* Header information */
  local exportdate "`c(current_date)' `c(current_time)'"
  local statavers "Stata `c(stata_version)'"
  local plsvers ""
  capture findfile plssem.ado
  if (!_rc) {
    mata: st_local("plsvers", plssem_xl_version(st_global("r(fn)")))
  }
  local datafile `"`c(filename)'"'
  if (`"`datafile'"' == "") {
    local datafile "(data not saved to a file)"
  }
  if (`isgroup') {
    display as text "note: the model was fitted with group(); only the global " _continue
    display as text "model is exported (the group results are not exported yet)"
  }

  /* Write the workbook */
  local filename `"`using'"'
  local modify = cond("`modify'" != "", "modify", "")
  if (("`replace'" != "") & `fexists') {
    capture erase `"`using'"'
    if (_rc) {
      display as error `"file `using' cannot be replaced (is it open in Excel?)"'
      exit 608
    }
  }
  capture noisily XLio
  local rc = _rc
  if (!`rc') {
    capture noisily mata: plssem_xl_export()
    local rc = _rc
  }
  if ((!`rc') & ("`picfile'" != "")) {
    PicSize `"`using'"' `"`picfile'"'
  }
  if ("`picfile'" != "") {
    capture erase `"`picfile'"'
  }
  if (`rc') {
    exit `rc'
  }

  display as text `"Results exported to {browse `"`using'"'}"'
  display as text "Sheets: `sheets'"

  return local sheets "`sheets'"
  return local filename `"`using'"'
end

program Rclear, rclass
  // clears r() so that results of a failed estat call are never stale
  return clear
end

program PicSize
  /* Display size of the path diagram: xl().put_picture() stores a
     placeholder size that Excel for Mac uses; the workbook is unzipped, the
     anchor of the picture is rewritten by plssem_xl_fixpic() (1,100 pixels
     wide, from the 2,400-pixel PNG) and the workbook is zipped again; if
     anything fails, the workbook is left as written */
  version 15.1
  args book png
  tempfile tmpd newbook
  local tmpd "`tmpd'_d"
  local newbook "`newbook'.xlsx"
  local here `"`c(pwd)'"'
  capture mkdir `"`tmpd'"'
  if (_rc) exit
  local ok = 0
  capture {
    quietly cd `"`tmpd'"'
    quietly unzipfile `"`book'"', replace
    mata: st_local("ok", strofreal(plssem_xl_fixpic(".", st_local("png"), 1100)))
    if (`ok') {
      local items : dir "." files "*"
      local dirs : dir "." dirs "*"
      quietly zipfile `items' `dirs', saving(`"`newbook'"', replace)
    }
  }
  local rc = _rc
  quietly cd `"`here'"'
  if (!`rc' & `ok') {
    capture copy `"`newbook'"' `"`book'"', replace
    local rc = _rc
  }
  capture erase `"`newbook'"'
  mata: plssem_xl_rmtree(st_local("tmpd"))
  if (`rc' | !`ok') {
    display as text "note: the size of the path diagram could not be set " ///
      "(Excel may show it small)"
  }
end

program EOrder, eclass
  // restores e() as saved by plssem_xl_esave() (see plssem_excel.mata)
  version 15.1
  mata: plssem_xl_erestore()
end

program ShowLink
  version 15.1
  syntax [, noHEADer noMEAStable noSTRUCTtable ]

  if (!c(noisily)) exit
  if ("`c(mode)'" == "batch") exit
  if ("`c(console)'" != "") exit
  if (("`header'" != "") & ("`meastable'" != "") & ("`structtable'" != "")) exit
  local id "`e(plssem_id)'"
  if ("`id'" == "") exit
  display
  display as text `"{stata plssem2excel, dialog resultsid(`id'):Export results to Excel}"'
end


program XLio
  /* Compiles plssem_xlio_do(), the only Mata code of plssem2excel that uses
     Stata's xl() class; the routines in lplssem.mlib call xl() through it
     (see plssem_xlio_*() in plssem_excel.mata).

     Why it is compiled here, at run time: Mata code that mentions xl() is
     tied to the build of xl() of the Stata that compiled it, so a library
     built with Stata 17 that used xl() directly failed in Stata 18 and 19
     (error 3021, "class compiled at different times"). Mata functions
     defined inside an ado-file are private to it and cannot be called from
     the library, so the code is written to a temporary do-file and run; it
     is recompiled at every call (it takes a few milliseconds), so a stale
     copy from an older version of this command is never used. */
  version 15.1

  tempname fh
  tempfile src
  capture mata: mata drop plssem_xlio_do()
  quietly file open `fh' using `"`src'"', write text replace
  file write `fh' `"version 15.1"' _n
  file write `fh' `"mata:"' _n
  file write `fh' `"transmorphic matrix plssem_xlio_do(string scalar m, transmorphic matrix a,"' _n
  file write `fh' `"  transmorphic matrix b, transmorphic matrix c, transmorphic matrix d)"' _n
  file write `fh' `"{"' _n
  file write `fh' `"  external class xl scalar plssem_xlio_B"' _n
  file write `fh' `"  if (m == "new") plssem_xlio_B = xl()"' _n
  file write `fh' `"  else if (m == "get_sheets") return(plssem_xlio_B.get_sheets())"' _n
  file write `fh' `"  else if (m == "close_book") {"' _n
  file write `fh' `"    plssem_xlio_B.close_book()"' _n
  file write `fh' `"    rmexternal("plssem_xlio_B")"' _n
  file write `fh' `"  }"' _n
  file write `fh' `"  else if (m == "load_book") plssem_xlio_B.load_book(a)"' _n
  file write `fh' `"  else if (m == "set_mode") plssem_xlio_B.set_mode(a)"' _n
  file write `fh' `"  else if (m == "add_sheet") plssem_xlio_B.add_sheet(a)"' _n
  file write `fh' `"  else if (m == "delete_sheet") plssem_xlio_B.delete_sheet(a)"' _n
  file write `fh' `"  else if (m == "set_sheet") plssem_xlio_B.set_sheet(a)"' _n
  file write `fh' `"  else if (m == "create_book") plssem_xlio_B.create_book(a, b, c)"' _n
  file write `fh' `"  else if (m == "put_string") plssem_xlio_B.put_string(a, b, c)"' _n
  file write `fh' `"  else if (m == "put_number") plssem_xlio_B.put_number(a, b, c)"' _n
  file write `fh' `"  else if (m == "put_picture") plssem_xlio_B.put_picture(a, b, c)"' _n
  file write `fh' `"  else if (m == "set_number_format") plssem_xlio_B.set_number_format(a, b, c)"' _n
  file write `fh' `"  else if (m == "set_font_bold") plssem_xlio_B.set_font_bold(a, b, c)"' _n
  file write `fh' `"  else if (m == "set_font_italic") plssem_xlio_B.set_font_italic(a, b, c)"' _n
  file write `fh' `"  else if (m == "set_horizontal_align") plssem_xlio_B.set_horizontal_align(a, b, c)"' _n
  file write `fh' `"  else if (m == "set_top_border") plssem_xlio_B.set_top_border(a, b, c)"' _n
  file write `fh' `"  else if (m == "set_bottom_border") plssem_xlio_B.set_bottom_border(a, b, c)"' _n
  file write `fh' `"  else if (m == "set_left_border") plssem_xlio_B.set_left_border(a, b, c)"' _n
  file write `fh' `"  else if (m == "set_right_border") plssem_xlio_B.set_right_border(a, b, c)"' _n
  file write `fh' `"  else if (m == "set_column_width") plssem_xlio_B.set_column_width(a, b, c)"' _n
  file write `fh' `"  else if (m == "set_font") plssem_xlio_B.set_font(a, b, c, d)"' _n
  file write `fh' `"  else if (m == "set_fill_pattern") plssem_xlio_B.set_fill_pattern(a, b, c, d)"' _n
  file write `fh' `"  else _error(3498, "plssem_xlio_do(): unknown method " + m)"' _n
  file write `fh' `"  return(J(0, 0, .))"' _n
  file write `fh' `"}"' _n
  file write `fh' `"end"' _n
  file close `fh'
  quietly run `"`src'"'
end
