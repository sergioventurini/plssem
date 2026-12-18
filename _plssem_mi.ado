*!_plssem_mi version 0.2.1
*!Written 13Dec2026
*!Written by Sergio Venturini and Mehmet Mehmetoglu
*!The following code is distributed under GNU General Public License version 3 (GPL-3)

/* Shared engine of plssem_mi and plssemc_mi: multiple imputation for PLS-SEM
   and PLSc-SEM with MI-Boot, Boot-MI and weighted Boot-MI; imputation, bootstrap
   and pooling are done in Mata (see plssem_mi.mata and plssem_mice.mata) */

program _plssem_mi, eclass
  version 15.1
  // dispatcher: the other programs of this file are found by Stata only once
  // _plssem_mi.ado is loaded, so plssem_mi/plssemc_mi always call _plssem_mi
  gettoken sub 0 : 0
  if ("`sub'" == "replay") {
    _plssem_mi_replay `0'
  }
  else if ("`sub'" == "estimate") {
    _plssem_mi_estimate `0'
  }
  else {
    display as error "_plssem_mi: unknown subcommand `sub'"
    exit 198
  }
end

program _plssem_mi_estimate, eclass
  version 15.1
  gettoken consistent 0 : 0
  local rngstate = c(rngstate)
  local cmdname = cond(`consistent', "plssemc_mi", "plssem_mi")
  local pcmd = cond(`consistent', "plssemc", "plssem")

  syntax anything(id="Measurement model" name=blocks) [if] [in], ///
    METhod(string) [ STRuctural(string) ADD(integer 30) BURNin(integer 20) ///
    IMPmethod(string) DONors(numlist integer >0 max=1) RESPECTorder ///
    PREDmatrix(name) Boot(integer 500) Seed(numlist integer >=0 max=1) ///
    Level(cilevel) INADmissible(string) ADMissible(string) ///
    Wscheme(string) INIT(string) ///
    Tol(real 1e-7) MAXiter(integer 100) CONVcrit(string) ROBust(string) ///
    ORDinal(varlist) noSCale RAWsum STATs noDOTs DIGits(integer 3) ///
    noHEADer noMEAStable noDISCRIMtable noSTRUCTtable LOADPval ///
    BINary(string) MISsing(string) k(string) GRoup(string) ///
    CORRelate(string) MIOptions(string) MIDisplay noCLeanup noEXCELlink ]

  /* Options:
     --------
     method(string)                 --> miboot, bootmi or wbootmi
     structural(string)             --> structural model specification
     add(integer 30)                --> number of imputations (m)
     burnin(integer 20)             --> number of sweeps of the chained
                                        equations sampler (mice's maxit)
     impmethod(string)              --> imputation method (pmm or norm)
     donors(numlist)                --> donor pool size for pmm (default 10)
     respectorder                   --> construct-aware predictor matrix that
                                        respects the causal ordering
     predmatrix(name)               --> user-supplied predictor matrix
     boot(integer 500)              --> bootstrap replicates (B)
     seed(numlist)                  --> random-number seed
     level(cilevel)                 --> confidence level
     inadmissible(string)           --> handling of inadmissible bootstrap
                                        draws in MI-Boot (replace, drop or
                                        ignore)
     admissible(string)             --> point fits rejected only when the
                                        weights do not converge (converged,
                                        the default, as the R code of
                                        plssemMI) or when any of the five
                                        admissibility checks fails (all)
     wscheme(), init(), tol(), maxiter(), convcrit(), robust(), ordinal(),
     noscale, rawsum                --> as in plssem/plssemc
     stats                          --> summary statistics of the indicators
     nodots                         --> no progress dots
     digits(), noheader, nomeastable, nodiscrimtable, nostructtable,
     loadpval                       --> display options as in plssem/plssemc
     binary(), missing(), k(), group(), correlate(), mioptions(),
     midisplay                      --> not allowed
   */

  /* Options not allowed */
  if (`"`binary'"' != "") {
    display as error "option binary() is not yet available with `cmdname'"
    exit 198
  }
  if (`"`missing'`k'"' != "") {
    display as error "options missing() and k() are not allowed with `cmdname': " ///
      "missing values are multiply imputed"
    exit 198
  }
  if (`"`group'"' != "") {
    display as error "option group() is not allowed with `cmdname'"
    exit 198
  }
  if (`"`correlate'"' != "") {
    display as error "option correlate() is not allowed with `cmdname'"
    exit 198
  }
  if (`"`mioptions'`midisplay'"' != "") {
    display as error "options mioptions() and midisplay are no longer available: " ///
      "`cmdname' imputes the data internally (see {help plssem_mi})"
    exit 198
  }
  if (("`rawsum'" != "") & `consistent') {
    display as error "option rawsum is not allowed with plssemc_mi"
    exit 198
  }
  if (strpos(`"`blocks' `structural'"', "*")) {
    display as error "interaction terms are not yet available with `cmdname'"
    exit 198
  }

  /* Check the multiple imputation options */
  local method = strlower(strtrim("`method'"))
  if (!inlist("`method'", "miboot", "bootmi", "wbootmi")) {
    display as error "method() must be one of miboot, bootmi or wbootmi"
    exit 198
  }
  if ("`impmethod'" == "") {
    local impmethod "pmm"
  }
  local impmethod = strlower(strtrim("`impmethod'"))
  if (!inlist("`impmethod'", "pmm", "norm")) {
    display as error "impmethod() must be either pmm or norm"
    exit 198
  }
  if ("`donors'" != "") {
    if ("`impmethod'" == "norm") {
      display as error "option donors() is allowed only with impmethod(pmm)"
      exit 198
    }
  }
  else {
    local donors = 10
  }
  if ((`"`ordinal'"' != "") & ("`impmethod'" == "norm")) {
    display as error "option ordinal() requires impmethod(pmm) (norm would " ///
      "impute non-integer values)"
    exit 198
  }
  if (`add' < 1) {
    display as error "add() must be a positive integer"
    exit 198
  }
  if (`burnin' < 0) {
    display as error "burnin() must be a nonnegative integer"
    exit 198
  }
  if (`boot' < 2) {
    display as error "boot() must be an integer larger than 1"
    exit 198
  }
  if ("`inadmissible'" == "") {
    local inadmissible "replace"
  }
  local inadmissible = strlower(strtrim("`inadmissible'"))
  if (!inlist("`inadmissible'", "replace", "drop", "ignore")) {
    display as error "inadmissible() must be one of replace, drop or ignore"
    exit 198
  }
  if (("`inadmissible'" != "replace") & ("`method'" != "miboot")) {
    display as text "note: inadmissible() concerns the bootstrap draws of " ///
      "method(miboot) and is ignored"
  }
  if ("`admissible'" == "") {
    local admissible "converged"
  }
  local admissible = strlower(strtrim("`admissible'"))
  if (!inlist("`admissible'", "all", "converged")) {
    display as error "admissible() must be either all or converged"
    exit 198
  }
  if (("`predmatrix'" != "") & ("`respectorder'" != "")) {
    display as text "note: respectorder ignored because predmatrix() is specified"
    local respectorder ""
  }

  /* The data must not be mi set */
  capture quietly mi query
  if ("`r(style)'" != "") {
    display as error "data are {bf:mi set}: `cmdname' imputes the original " ///
      "incomplete data internally; use the data before {bf:mi set}"
    exit 459
  }

  /* Estimation sample (missing values in the indicators are kept) */
  marksample touse, novarlist

  /* Parse and validate the model with plssem/plssemc */
  local popts ""
  if (`"`structural'"' != "") local popts `"`popts' structural(`structural')"'
  if ("`wscheme'" != "") local popts "`popts' wscheme(`wscheme')"
  if ("`init'" != "") local popts "`popts' init(`init')"
  if ("`convcrit'" != "") local popts "`popts' convcrit(`convcrit')"
  if ("`robust'" != "") local popts "`popts' robust(`robust')"
  if (`"`ordinal'"' != "") local popts "`popts' ordinal(`ordinal')"
  local popts `"`popts' tol(`tol') maxiter(`maxiter') `scale' `rawsum'"'
  // missing(mean) keeps all the rows; should it fail, the complete cases are
  // used: only the model structure is needed here (the fallback was needed
  // for a plssem bug with missing() and no structural model, fixed 11Dec2026)
  capture quietly `pcmd' `blocks' if `touse', `popts' missing(mean)
  if (_rc) {
    capture noisily quietly `pcmd' `blocks' if `touse', `popts'
    if (_rc) {
      display as error "the model specification could not be processed by `pcmd'"
      exit _rc
    }
  }
  tempname adj_meas adj_struct modes
  matrix `adj_meas' = e(adj_meas)
  local mvs `"`e(mvs)'"'
  local mvs_orig `"`e(mvs_orig)'"'
  local lvs `"`e(lvs)'"'
  local reflective `"`e(reflective)'"'
  local formative `"`e(formative)'"'
  local props `"`e(properties)'"'
  local isstruct : list posof "structural" in props
  if (`isstruct') {
    matrix `adj_struct' = e(adj_struct)
    mata: st_local("isrecursive", ///
      strofreal(plssem_isrecursive(st_matrix("`adj_struct'"))))
  }
  else {
    local num_lv : word count `lvs'
    matrix `adj_struct' = J(`num_lv', `num_lv', 0)
    matrix rownames `adj_struct' = `lvs'
    matrix colnames `adj_struct' = `lvs'
  }
  local init_used : word 1 of `props'
  local wscheme_used : word 2 of `props'
  local convcrit_used = cond(strpos(" `props' ", " square "), "square", "relative")
  if (!`: list mvs === mvs_orig' & ("`mvs_orig'" != "")) {
    display as error "interaction terms are not yet available with `cmdname'"
    exit 198
  }
  local num_lv : word count `lvs'
  matrix `modes' = J(`num_lv', 1, 1)
  local i = 1
  foreach var in `lvs' {
    if (`: list var in reflective') {
      matrix `modes'[`i', 1] = 0
    }
    local ++i
  }
  quietly count if `touse'
  local N = r(N)
  if (`N' < 3) {
    error 2001
  }

  /* Summary statistics of the indicators (observed values) */
  if ("`stats'" != "") {
    tempname indstats
    local num_ind : word count `mvs'
    matrix `indstats' = J(`num_ind', 7, .)
    local kk = 1
    foreach ind in `mvs' {
      quietly summarize `ind' if `touse', detail
      matrix `indstats'[`kk', 1] = r(mean)
      matrix `indstats'[`kk', 2] = r(sd)
      matrix `indstats'[`kk', 3] = r(p50)
      matrix `indstats'[`kk', 4] = r(min)
      matrix `indstats'[`kk', 5] = r(max)
      matrix `indstats'[`kk', 6] = r(N)
      quietly count if missing(`ind') & `touse'
      matrix `indstats'[`kk', 7] = r(N)
      local ++kk
    }
    matrix rownames `indstats' = `mvs'
    matrix colnames `indstats' = "mean" "sd" "median" "min" "max" "N" "missing"
  }

  /* Run the analysis in Mata */
  if ("`seed'" != "") {
    set seed `seed'
  }
  local mi_touse "`touse'"
  local mi_mvs "`mvs'"
  local mi_lvs "`lvs'"
  local mi_adjmeas "`adj_meas'"
  local mi_adjstruct "`adj_struct'"
  local mi_modes "`modes'"
  local mi_ordinal "`ordinal'"
  local mi_robust "`robust'"
  local mi_wscheme "`wscheme_used'"
  local mi_convcrit "`convcrit_used'"
  local mi_init "`init_used'"
  local mi_tol "`tol'"
  local mi_maxiter "`maxiter'"
  local mi_structural = (`isstruct' > 0)
  local mi_rawsum = ("`rawsum'" != "")
  local mi_consistent "`consistent'"
  local mi_noscale = ("`scale'" != "")
  local mi_inadmiss "`inadmissible'"
  local mi_admrule "`admissible'"
  local mi_method "`method'"
  local mi_impmethod "`impmethod'"
  local mi_add "`add'"
  local mi_burnin "`burnin'"
  local mi_donors "`donors'"
  local mi_boot "`boot'"
  local mi_seed = cond("`seed'" == "", ".", "`seed'")
  local mi_level "`level'"
  local mi_dots = ("`dots'" == "")
  local mi_predmat "`predmatrix'"
  local mi_respect = ("`respectorder'" != "")

  tempname r_b r_V r_ci r_se r_pval r_df r_fmi r_nfb r_lbreps r_pbreps ///
    r_owbreps r_bootw r_loadings r_ow r_owse r_owci r_pathcoef
  foreach nm in b V ci se pval df fmi nfb lbreps pbreps owbreps bootw ///
    loadings ow owse owci pathcoef {
    local r_`nm' "`r_`nm''"
  }
  mata: plssem_mi_cmd()

  /* Names */
  local names `"`r_names'"'
  local wnames `"`r_wnames'"'
  local num_load : word count `wnames'
  local dnames ""
  foreach nm of local names {
    gettoken eq rest : nm, parse(":")
    gettoken colon par : rest, parse(":")
    if (`: list par in lvs') {
      local dnames "`dnames' `=abbrev("`par'", 15)'->`=abbrev("`eq'", 15)'"
    }
    else {
      local dnames "`dnames' `=abbrev("`eq'", 15)'->`=abbrev("`par'", 15)'"
    }
  }
  local wdnames ""
  foreach nm of local wnames {
    gettoken eq rest : nm, parse(":")
    gettoken colon par : rest, parse(":")
    local wdnames "`wdnames' `=abbrev("`eq'", 15)'->`=abbrev("`par'", 15)'"
  }
  matrix colnames `r_b' = `names'
  matrix rownames `r_V' = `names'
  matrix colnames `r_V' = `names'
  foreach nm in ci se pval {
    matrix colnames `r_`nm'' = `names'
  }
  matrix rownames `r_ci' = ll ul
  matrix colnames `r_owci' = `wnames'
  matrix rownames `r_owci' = ll ul
  matrix rownames `r_loadings' = `: rownames `adj_meas''
  matrix colnames `r_loadings' = `: colfullnames `adj_meas''
  matrix rownames `r_ow' = `: rownames `adj_meas''
  matrix colnames `r_ow' = `: colfullnames `adj_meas''
  matrix rownames `r_owse' = `: rownames `adj_meas''
  matrix colnames `r_owse' = `: colfullnames `adj_meas''
  local n_paths = colsof(`r_b') - `num_load'
  if (`n_paths' > 0) {
    matrix rownames `r_pathcoef' = `lvs'
    matrix colnames `r_pathcoef' = `lvs'
  }
  if ("`method'" == "miboot") {
    matrix colnames `r_df' = `names'
    matrix colnames `r_fmi' = `names'
    matrix colnames `r_nfb' = n_failed_boot
  }
  else {
    local lnames ""
    local pnames ""
    local k = 1
    foreach nm of local names {
      if (`k' <= `num_load') local lnames "`lnames' `nm'"
      else local pnames "`pnames' `nm'"
      local ++k
    }
    matrix colnames `r_lbreps' = `lnames'
    if (`n_paths' > 0) matrix colnames `r_pbreps' = `pnames'
    matrix colnames `r_owbreps' = `wnames'
    matrix colnames `r_bootw' = incomplete_rows
  }

  /* Label the latent variable scores */
  local now "`c(current_date)', `c(current_time)'"
  local now : list clean now
  foreach var of varlist `lvs' {
    label variable `var' "Scores of `var' latent variable (MI average) [`now']"
  }

  /* Post the results */
  ereturn post `r_b' `r_V', esample(`touse') obs(`N') properties("b V")
  ereturn scalar m = `add'
  ereturn scalar B = `boot'
  ereturn scalar n_failed_plsc = `r_n_failed_plsc'
  ereturn scalar level = `level'
  ereturn scalar burnin = `burnin'
  ereturn scalar n_paths = `n_paths'
  ereturn scalar tolerance = `tol'
  ereturn scalar maxiter = `maxiter'
  if ("`impmethod'" == "pmm") {
    ereturn scalar donors = `donors'
  }
  if ("`seed'" != "") {
    ereturn scalar seed = `seed'
  }
  if ("`method'" == "miboot") {
    ereturn scalar m_eff = `r_m_eff'
    ereturn matrix df_mi = `r_df'
    ereturn matrix fmi = `r_fmi'
    ereturn matrix n_failed_boot = `r_nfb'
  }
  else {
    ereturn scalar B_eff = `r_B_eff'
    ereturn matrix loadings_breps = `r_lbreps'
    if (`n_paths' > 0) ereturn matrix pathcoef_breps = `r_pbreps'
    ereturn matrix ow_breps = `r_owbreps'
    ereturn matrix boot_w = `r_bootw'
  }
  ereturn matrix ci = `r_ci'
  ereturn matrix pvalues = `r_pval'
  ereturn matrix loadings = `r_loadings'
  if (`n_paths' > 0) ereturn matrix pathcoef = `r_pathcoef'
  ereturn matrix outerweights = `r_ow'
  ereturn matrix ow_se = `r_owse'
  ereturn matrix ow_ci = `r_owci'
  ereturn matrix adj_meas = `adj_meas'
  if (`n_paths' > 0) ereturn matrix adj_struct = `adj_struct'
  if ("`stats'" != "") ereturn matrix indstats = `indstats'

  ereturn local rngstate "`rngstate'"
  ereturn local admissible_rule "`admissible'"
  ereturn local inadmissible "`inadmissible'"
  if ("`predmatrix'" != "") ereturn local predmatrix "`predmatrix'"
  ereturn local respectorder "`respectorder'"
  ereturn local impmethod "`impmethod'"
  ereturn local method "`method'"
  ereturn local convcrit "`convcrit_used'"
  ereturn local init "`init_used'"
  ereturn local wscheme "`wscheme_used'"
  if (`n_paths' == 0) ereturn local wscheme ""
  ereturn local rawsum "`rawsum'"
  ereturn local ordinal "`ordinal'"
  ereturn local robust "`robust'"
  ereturn local struct_spec `"`structural'"'
  ereturn local formative `"`formative'"'
  ereturn local reflective `"`reflective'"'
  ereturn local mvs `"`mvs'"'
  ereturn local lvs `"`lvs'"'
  ereturn local consistent = cond(`consistent', "consistent", "")
  ereturn local predict "plssem_p"
  ereturn local title "Multiple imputation PLS-SEM"
  mata: st_local("cmdl", strtrim(st_local("0")))
  ereturn local cmdline `"`cmdname' `cmdl'"'
  ereturn local cmd "`cmdname'"
  mata: st_local("plssem_id", plssem_xl_newid())
  ereturn local plssem_id "`plssem_id'"

  _plssem_mi_display, digits(`digits') `header' `meastable' ///
    `structtable' `loadpval' `stats'
  
  /* Non-recursive structural model [[SV 13Dec2026]] */
  if (("`isrecursive'" == "0") & c(noisily)) {
    display as error "warning: the structural model is not recursive " _continue
    display as error "(it includes feedback loops or reciprocal paths)"
    display as error _skip(9) "the path coefficients are estimated by OLS " _continue
    display as error "equation by equation, ignoring the simultaneity"
  }

  /* Link to export the results to Excel [[SV 18Dec2026]] */
  if ("`excellink'" == "") {
    capture findfile plssem2excel.ado
    if (!_rc) plssem2excel, showlink `header' `meastable' `structtable'
  }
end

program _plssem_mi_replay, eclass
  version 15.1
  syntax [, METhod(string) Level(cilevel) DIGits(integer 3) noHEADer ///
    noMEAStable noDISCRIMtable noSTRUCTtable LOADPval STATs noEXCELlink ]

  local method = strlower(strtrim("`method'"))
  local curmethod "`e(method)'"
  if ("`method'" == "") {
    local method "`curmethod'"
  }
  if (!inlist("`method'", "miboot", "bootmi", "wbootmi")) {
    display as error "method() must be one of miboot, bootmi or wbootmi"
    exit 198
  }
  if ("`method'" != "`curmethod'") {
    if (("`method'" == "miboot") | ("`curmethod'" == "miboot")) {
      display as error "the current results were obtained with method(`curmethod'); " ///
        "method(`method') requires a new estimation"
      exit 198
    }
  }

  /* Recompute only if the method or the confidence level change */
  if (("`method'" != "`curmethod'") | (`level' != e(level))) {
    local mi_method "`method'"
    local mi_level "`level'"
    tempname r_b r_V r_ci r_se r_pval r_loadings r_ow r_owse r_owci r_pathcoef
    foreach nm in b V ci se pval loadings ow owse owci pathcoef {
      local r_`nm' "`r_`nm''"
    }
    mata: plssem_mi_recompute()
    tempname names
    local names : colfullnames e(b)
    matrix colnames `r_ci' = `names'
    matrix rownames `r_ci' = ll ul
    if ("`method'" == "miboot") {
      ereturn matrix ci = `r_ci'
    }
    else {
      matrix colnames `r_b' = `names'
      matrix rownames `r_V' = `names'
      matrix colnames `r_V' = `names'
      matrix colnames `r_pval' = `names'
      matrix colnames `r_owci' = `: colfullnames e(ow_ci)'
      matrix rownames `r_owci' = ll ul
      foreach nm in loadings ow owse {
        matrix rownames `r_`nm'' = `: rownames e(adj_meas)'
        matrix colnames `r_`nm'' = `: colfullnames e(adj_meas)'
      }
      if (e(n_paths) > 0) {
        matrix rownames `r_pathcoef' = `e(lvs)'
        matrix colnames `r_pathcoef' = `e(lvs)'
      }
      ereturn repost b = `r_b' V = `r_V'
      ereturn matrix ci = `r_ci'
      ereturn matrix pvalues = `r_pval'
      ereturn matrix loadings = `r_loadings'
      ereturn matrix outerweights = `r_ow'
      ereturn matrix ow_se = `r_owse'
      ereturn matrix ow_ci = `r_owci'
      if (e(n_paths) > 0) ereturn matrix pathcoef = `r_pathcoef'
      ereturn local method "`method'"
    }
    ereturn scalar level = `level'
    // the results have changed: new identifier [[SV 18Dec2026]]
    mata: st_local("plssem_id", plssem_xl_newid())
    ereturn local plssem_id "`plssem_id'"
  }

  _plssem_mi_display, digits(`digits') `header' `meastable' `structtable' ///
    `loadpval' `stats'

  /* Link to export the results to Excel [[SV 18Dec2026]] */
  if (("`excellink'" == "") & !strpos(`"`e(cmdline)'"', "noexcel")) {
    capture findfile plssem2excel.ado
    if (!_rc) plssem2excel, showlink `header' `meastable' `structtable'
  }
end

program _plssem_mi_display
  version 15.1
  syntax [, DIGits(integer 3) noHEADer noMEAStable noSTRUCTtable LOADPval ///
    STATs ]

  if (`digits' < 0) {
    display as error "number of digits to display must be a nonnegative integer"
    exit 198
  }

  if ("`header'" == "") {
    mkheader_mi, digits(5)
  }

  if (("`stats'" != "") & ("`: e(matrices)'" != "")) {
    capture confirm matrix e(indstats)
    if (!_rc) {
      tempname indstats
      matrix `indstats' = e(indstats)
      local num_ind = rowsof(`indstats')
      mktable, matrix(`indstats') digits(`digits') firstcolname("Indicator") ///
        title("Table of summary statistics for indicator variables (observed values)") ///
        firstcolwidth(14) colwidth(12) hlines(`num_ind') novlines stats
    }
  }

  mata: st_local("num_load", strofreal(rows(st_matrix("e(adj_meas)"))))
  local num_ind = `num_load'
  if ("`meastable'" == "") {
    tempname loadings
    matrix `loadings' = e(loadings)
    mktable, matrix(`loadings') digits(`digits') firstcolname("") ///
      title("Measurement model - Standardized loadings") firstcolwidth(14) ///
      colwidth(14) hlines(`num_ind') novlines
    if ("`loadpval'" != "") {
      tempname lpval
      mata: st_matrix("`lpval'", plssem_vec_to_matrix( ///
        st_matrix("e(pvalues)")[1, 1..`num_load']', st_matrix("e(adj_meas)")))
      matrix rownames `lpval' = `: rownames e(adj_meas)'
      matrix colnames `lpval' = `: colfullnames e(adj_meas)'
      mktable, matrix(`lpval') digits(`digits') firstcolname("") ///
        title("Measurement model - Standardized loading p-values") ///
        firstcolwidth(14) colwidth(14) hlines(`num_ind') novlines
    }
  }

  if ((e(n_paths) > 0) & ("`structtable'" == "")) {
    tempname pathtab endo exo
    mata: st_matrix("`pathtab'", plssem_pathtab( ///
      st_matrix("e(pathcoef)") :/ st_matrix("e(adj_struct)"), ///
      plssem_vec_to_matrix(st_matrix("e(pvalues)")[1, ///
        (`num_load' + 1)..cols(st_matrix("e(pvalues)"))]', st_matrix("e(adj_struct)"))))
    mata: st_matrix("`endo'", colsum(st_matrix("e(adj_struct)")) :> 0)
    mata: st_matrix("`exo'", rowsum(st_matrix("e(adj_struct)")) :> 0)
    local pathtab_rown ""
    local idx = 1
    foreach lv in `: rownames e(adj_struct)' {
      if (`exo'[`idx', 1]) local pathtab_rown "`pathtab_rown' `lv' ."
      local ++idx
    }
    local pathtab_coln ""
    local idx = 1
    foreach lv in `: colnames e(adj_struct)' {
      if (`endo'[1, `idx']) local pathtab_coln "`pathtab_coln' `lv'"
      local ++idx
    }
    matrix rownames `pathtab' = `pathtab_rown'
    matrix colnames `pathtab' = `pathtab_coln'
    local hline_path = rowsof(`pathtab')
    mktable, matrix(`pathtab') digits(`digits') firstcolname("Variable") ///
      title("Structural model - Standardized path coefficients") ///
      firstcolwidth(14) colwidth(14) hlines(`hline_path') novlines path
  }

  /* Table of pooled estimates (p-values are in the structural table and in
     e(pvalues)) */
  tempname tab
  mata: st_local("K", strofreal(cols(st_matrix("e(b)"))))
  if ("`e(method)'" == "miboot") {
    mata: st_matrix("`tab'", (st_matrix("e(b)") \ ///
      sqrt(diagonal(st_matrix("e(V)")))' \ st_matrix("e(ci)") \ ///
      st_matrix("e(df_mi)") \ st_matrix("e(fmi)"))')
    matrix colnames `tab' = "Estimate" "SE" "Lower" "Upper" "df" "FMI"
    local cititle "t-based CI (Rubin's rules)"
  }
  else {
    mata: st_matrix("`tab'", (st_matrix("e(b)") \ ///
      sqrt(diagonal(st_matrix("e(V)")))' \ st_matrix("e(ci)"))')
    matrix colnames `tab' = "Estimate" "SE" "Lower" "Upper"
    local cititle = cond("`e(method)'" == "bootmi", "percentile CI", ///
      "weighted percentile CI")
  }
  local rn ""
  local maxlen = 9
  local lvs `"`e(lvs)'"'
  foreach nm in `: colfullnames e(b)' {
    gettoken eq rest : nm, parse(":")
    gettoken colon par : rest, parse(":")
    if (`: list par in lvs') {
      local lab "`=abbrev("`par'", 15)'->`=abbrev("`eq'", 15)'"
    }
    else {
      local lab "`=abbrev("`eq'", 15)'->`=abbrev("`par'", 15)'"
    }
    local rn "`rn' `lab'"
    local maxlen = max(`maxlen', strlen("`lab'"))
  }
  matrix rownames `tab' = `rn'
  local hl "`num_load' `K'"
  if (`num_load' == `K') local hl "`K'"
  mktable, matrix(`tab') digits(`digits') firstcolname("Parameter") ///
    title("Pooled estimates - `=e(level)'% `cititle'") ///
    firstcolwidth(`=`maxlen' + 3') colwidth(10) hlines(`hl') novlines
  
  if ("`e(method)'" != "miboot") {
    display as text "{p 0 0 2}Note: p-values use the bootstrap standard " ///
      "errors and the normal distribution.{p_end}"
  }
end
