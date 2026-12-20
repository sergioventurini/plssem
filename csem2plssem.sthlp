{smcl}
{* *! version 0.1.1  20Dec2026}{...}
{vieweralsosee "plssem" "help plssem"}{...}
{vieweralsosee "plssemc" "help plssemc"}{...}
{vieweralsosee "lavaan2plssem" "help lavaan2plssem"}{...}
{vieweralsosee "sem2plssem" "help sem2plssem"}{...}
{vieweralsosee "smartpls2plssem" "help smartpls2plssem"}{...}
{viewerjumpto "Syntax" "csem2plssem##syntax"}{...}
{viewerjumpto "Description" "csem2plssem##description"}{...}
{viewerjumpto "Options" "csem2plssem##options"}{...}
{viewerjumpto "Reading the script" "csem2plssem##script"}{...}
{viewerjumpto "Arguments of csem()" "csem2plssem##arguments"}{...}
{viewerjumpto "Examples" "csem2plssem##examples"}{...}
{viewerjumpto "Stored results" "csem2plssem##results"}{...}
{viewerjumpto "Authors" "csem2plssem##authors"}{...}
{title:Title}

{p 4 19 2}
{hi:csem2plssem} {hline 2} Translate a call to cSEM::csem() in an R script into a {helpb plssem} command{p_end}


{marker syntax}{...}
{title:Syntax}

{p 8 19 2}{cmd:csem2plssem} {cmd:using} {it:filename} [{cmd:,} {it:options}]

{p 4 4 2}{it:filename} is an R script containing one or more calls to {cmd:csem()} (or {cmd:cSEM::csem()}).{p_end}

{synoptset 28 tabbed}{...}
{synopthdr}
{synoptline}
{synopt:{opt call(#)}}the call to translate, when the script has several{p_end}
{synopt:{opt plssem}}produce a {helpb plssem} command whatever {cmd:.disattenuate} says{p_end}
{synopt:{opt plssemc}}produce a {helpb plssemc} command whatever {cmd:.disattenuate} says{p_end}
{synopt:{opt run}}run the command{p_end}
{synopt:{cmd:saving(}{it:filename}[{cmd:, replace}]{cmd:)}}write the command to a do-file{p_end}
{synopt:{opt opt:ions(string)}}options appended to the command{p_end}
{synopt:{opt nonotes}}do not report the arguments and the parts of the model that are ignored{p_end}
{synoptline}


{marker description}{...}
{title:Description}

{pstd}
{cmd:csem2plssem} reads an R script, finds the calls to {cmd:csem()} of the R package {bf:cSEM}, and translates
one of them into the {helpb plssem} or {helpb plssemc} command that estimates the same model with the same
settings: the model (in lavaan syntax, translated as by {helpb lavaan2plssem}) and the arguments of the call that
have a counterpart in {cmd:plssem}. The script is read, not run: R is not needed.{p_end}

{pstd}
The command is displayed (with a link that runs it) and returned in {cmd:r(cmd)}, with notes on how the arguments
were translated and on what is ignored. Arguments that would make {cmd:plssem} estimate a different model (another
estimator of the weights or of the paths, unsupported modes, user-given reliabilities, ...) stop the command with an
error.{p_end}

{pstd}
The translation has been checked against cSEM 0.7.1 on the ECSI, corporate reputation and Benitez et al. (2020)
models: path coefficients, loadings and weights agree within 1e-7 (PLS and PLSc, all weighting schemes and
convergence criteria, Spearman correlations, modes, subsets and groups).{p_end}


{marker options}{...}
{title:Options}

{phang}
{opt call(#)} picks the {it:#}th call to {cmd:csem()} in the script (in order of appearance). With several calls and
no {opt call()}, {cmd:csem2plssem} stops and lists the calls, with their line numbers and the objects they are
assigned to.

{phang}
{opt plssem} and {opt plssemc} produce a {cmd:plssem} or {cmd:plssemc} command, whatever {cmd:.disattenuate} says;
the choice is reported in the notes.

{phang}
{opt run} runs the command after displaying it. The variables of the model must be in the data in memory.

{phang}
{cmd:saving(}{it:filename}[{cmd:, replace}]{cmd:)} writes the command, preceded by the notes as comments, to a
do-file; the extension {cmd:.do} is added if {it:filename} has none.

{phang}
{opt options(string)} appends {it:string} to the options of the command, e.g. {cmd:options(digits(4))}.

{phang}
{opt nonotes} does not report (nor write to the do-file of {cmd:saving()}) the notes on what is ignored.


{marker script}{...}
{title:Reading the script}

{pstd}
The script is parsed as R code: strings with {cmd:"} or {cmd:'} (and raw strings {cmd:r"(...)"}), comments,
arguments over several lines, named, partially named ({cmd:.disatt = F}) and positional arguments (matched as R
does), {cmd:TRUE}/{cmd:FALSE} and {cmd:T}/{cmd:F}, numbers in any R notation ({cmd:1e-07}, {cmd:30L}), {cmd:c()}
and {cmd:list()}, and abbreviated choices ({cmd:"boot"} for {cmd:"bootstrap"}).{p_end}

{pstd}
{cmd:.model} may be a string or the name of an object: its value is the last assignment of that object before the
call ({cmd:<-}, {cmd:=}, {cmd:<<-}, or {cmd:->} of a string). A model that cannot be read without running R (built
with {cmd:paste()}, read from a file, ...) is an error: use {helpb lavaan2plssem} with the text of the model. The same
holds for the other arguments that are translated.{p_end}


{marker arguments}{...}
{title:Arguments of csem()}

{p2colset 5 36 38 2}{...}
{p2col:{it:csem() argument}}{it:plssem}{p_end}
{p2line}
{p2col:{cmd:.model}}the blocks and {cmd:structural()}, as {helpb lavaan2plssem}; a model without structural part gets
{cmd:init(eigen)} (the weights then differ from cSEM's){p_end}
{p2col:{cmd:.disattenuate} (TRUE)}{cmd:plssemc} if the model has common factors ({cmd:=~}); {cmd:plssem} if FALSE or
composites only (PLSc then changes nothing){p_end}
{p2col:{cmd:.approach_weights}}only {cmd:"PLS-PM"}; anything else is an error{p_end}
{p2col:{cmd:.PLS_weight_scheme_inner}}{cmd:wscheme()}{p_end}
{p2col:{cmd:.PLS_modes}}{cmd:"modeA"} {cmd:>}, {cmd:"modeB"} {cmd:<}, by construct or for all; other modes are an
error, and so is a mode that contradicts the type of block with PLSc{p_end}
{p2col:{cmd:.iter_max}}{cmd:maxiter()}{p_end}
{p2col:{cmd:.tolerance} (1e-05), {cmd:.conv_criterion}}{cmd:"diff_absolute"} (max |change| < t) is
{cmd:convcrit(square) tol(}t^2{cmd:)}; {cmd:"diff_squared"} {cmd:convcrit(square) tol(}t{cmd:)};
{cmd:"diff_relative"} {cmd:convcrit(relative) tol(}t{cmd:)}. Always written, since the defaults differ{p_end}
{p2col:{cmd:.PLS_approach_cf}}with PLSc, only {cmd:"dist_squared_euclid"} (the default); anything else is an
error{p_end}
{p2col:{cmd:.approach_cor_robust}}{cmd:robust(spearman)}, {cmd:robust(mcd)} (cSEM's MCD algorithm differs from
{cmd:plssem}'s: the estimates differ){p_end}
{p2col:{cmd:.resample_method}, {cmd:.R}, {cmd:.seed}}{cmd:"bootstrap"}: {cmd:boot()} (499 by default) and
{cmd:seed()}; R and Stata draw different samples. {cmd:"jackknife"} is ignored{p_end}
{p2col:{cmd:.id}}{cmd:group()}; {cmd:plssem} also compares the groups; {cmd:plssemc} compares them by bootstrap only, so {cmd:boot(200)} is added when the call has no resampling{p_end}
{p2col:{cmd:.approach_2ndorder}}higher-order constructs use repeated indicators in {cmd:plssem} (cSEM: two-stage or
mixed approach): the estimates differ{p_end}
{p2col:{cmd:.approach_nl}}interactions use product indicators in {cmd:plssem} (cSEM: products of construct scores):
the estimates differ{p_end}
{p2col:{cmd:.estimate_structural}}FALSE: {cmd:structural()} is kept, since cSEM uses it for the inner weights{p_end}
{p2col:{cmd:.approach_paths}}only {cmd:"OLS"}; {cmd:"2SLS"} is an error{p_end}
{p2col:{cmd:.PLS_ignore_structural_model}}TRUE is an error (ignored with the path scheme, as in cSEM){p_end}
{p2col:{cmd:.reliabilities}}given reliabilities are an error{p_end}
{p2col:{cmd:.data}}reported: {cmd:plssem} uses the data in memory (use {cmd:if}/{cmd:in} for a subset){p_end}
{p2col:other arguments}ignored and listed ({cmd:.handle_inadmissibles}, {cmd:.sign_change_option},
{cmd:.resample_method2}, {cmd:.R2}, {cmd:.dominant_indicators}, {cmd:.starting_values}, {cmd:.normality},
{cmd:.instruments}, {cmd:.user_funs}, {cmd:.eval_plan}){p_end}
{p2line}

{pstd}
With PLSc, correlated measurement errors of two indicators of the same common factor ({cmd:x1 ~~ x2}) are an error:
cSEM leaves that pair out of the correction factor, {cmd:plssemc} does not. Ordinal indicators cannot be detected
from the script (cSEM uses polychoric/polyserial correlations for ordered factors): add
{cmd:options(ordinal(}{it:varlist}{cmd:))}.{p_end}


{marker examples}{...}
{title:Examples}

{pstd}List the calls of a script, then translate and run the second one{p_end}
{phang2}{cmd:. }{stata `"csem2plssem using ecsimobi_cSEM.R"':csem2plssem using ecsimobi_cSEM.R}{p_end}
{phang2}{cmd:. }{stata `"import delimited using ecsimobi.csv, case(preserve) clear"':import delimited using ecsimobi.csv, case(preserve) clear}{p_end}
{phang2}{cmd:. }{stata `"csem2plssem using ecsimobi_cSEM.R, call(2) run"':csem2plssem using ecsimobi_cSEM.R, call(2) run}{p_end}

{pstd}The first call of that script{p_end}
{phang2}{cmd:ecsi_res <- csem(.data = ecsi_data, .model = ecsi_mod, .PLS_weight_scheme_inner = "path",}{p_end}
{phang2}{cmd:  .disattenuate = TRUE, .tolerance = 1e-07)}{p_end}
{pstd}becomes{p_end}
{phang2}{cmd:plssemc (Expectation > CUEX1 CUEX2 CUEX3) ... , structural(...) wscheme(path) tol(1e-14) convcrit(square)}{p_end}


{marker results}{...}
{title:Stored results}

{pstd}
{cmd:csem2plssem} stores the following in {cmd:r()}:

{synoptset 15 tabbed}{...}
{p2col 5 15 19 2: Scalars}{p_end}
{synopt:{cmd:r(ncalls)}}number of calls to {cmd:csem()} in the script{p_end}
{synopt:{cmd:r(call)}}the call translated{p_end}
{synopt:{cmd:r(line)}}its line in the script{p_end}

{p2col 5 15 19 2: Macros}{p_end}
{synopt:{cmd:r(cmd)}}the {cmd:plssem} (or {cmd:plssemc}) command{p_end}
{synopt:{cmd:r(lvs)}}the latent variables of the command{p_end}
{synopt:{cmd:r(renamed)}}pairs {it:varname} {cmd:LV_}{it:varname} of the single-item constructs{p_end}
{synopt:{cmd:r(object)}}the R object the call is assigned to{p_end}
{synopt:{cmd:r(file)}}the R script{p_end}


{marker authors}{...}
{title:Authors}

{pstd} Sergio Venturini{break}
Department of Economics and Social Sciences{break}
Università Cattolica del Sacro Cuore, Italy{break}
{browse "mailto:sergio.venturini@unicatt.it":sergio.venturini@unicatt.it}{break}

{pstd} Mehmet Mehmetoglu{break}
Department of Psychology{break}
Norwegian University of Science and Technology{break}
{browse "mailto:mehmetm@svt.ntnu.no":mehmetm@svt.ntnu.no}{break}
{p_end}
