{smcl}
{* *! version 0.1.1  20Dec2026}{...}
{vieweralsosee "plssem" "help plssem"}{...}
{vieweralsosee "plssemc" "help plssemc"}{...}
{vieweralsosee "sem2plssem" "help sem2plssem"}{...}
{vieweralsosee "lavaan2plssem" "help lavaan2plssem"}{...}
{vieweralsosee "csem2plssem" "help csem2plssem"}{...}
{viewerjumpto "Syntax" "smartpls2plssem##syntax"}{...}
{viewerjumpto "Description" "smartpls2plssem##description"}{...}
{viewerjumpto "Options" "smartpls2plssem##options"}{...}
{viewerjumpto "Translation" "smartpls2plssem##rules"}{...}
{viewerjumpto "Examples" "smartpls2plssem##examples"}{...}
{viewerjumpto "Stored results" "smartpls2plssem##results"}{...}
{viewerjumpto "Authors" "smartpls2plssem##authors"}{...}
{title:Title}

{p 4 23 2}
{hi:smartpls2plssem} {hline 2} Translate a SmartPLS 3 or SmartPLS 4 report into a {helpb plssem} command{p_end}


{marker syntax}{...}
{title:Syntax}

{p 8 23 2}{cmd:smartpls2plssem} {cmd:using} {it:filename} [{cmd:,} {it:options}]

{p 4 4 2}{it:filename} is a SmartPLS report exported to Excel ({cmd:.xlsx}).{p_end}

{synoptset 28 tabbed}{...}
{synopthdr}
{synoptline}
{synopt:{opt plssem}}produce a {helpb plssem} command, also for a consistent PLS report{p_end}
{synopt:{opt plssemc}}produce a {helpb plssemc} command, also for a PLS report{p_end}
{synopt:{opt run}}run the command{p_end}
{synopt:{cmd:saving(}{it:filename}[{cmd:, replace}]{cmd:)}}write the command to a do-file{p_end}
{synopt:{opt opt:ions(string)}}options appended to the command{p_end}
{synopt:{opt nonotes}}do not report the settings that are ignored{p_end}
{synoptline}


{marker description}{...}
{title:Description}

{pstd}
{cmd:smartpls2plssem} reads a report exported by SmartPLS 3 or SmartPLS 4 to Excel (in SmartPLS: export ->
Excel) and produces the {helpb plssem} or {helpb plssemc} command that estimates the same model with the same
algorithm settings. The version is read from the citation line at the top of the report; the model (inner and
outer model) and the settings are read from the report sheet ({cmd:Complete}), by their titles. Reports of the
PLS-SEM algorithm, consistent PLS, bootstrapping, FIMIX-PLS, IPMA and PLSpredict are accepted: only the model and
the algorithm settings are used.{p_end}

{pstd}
SmartPLS project files are encrypted: project files and folders ({cmd:.splsm}, {cmd:.splscb}, {cmd:.splsge},
{cmd:.splspm}), zipped projects and their {cmd:.meta} and {cmd:.settings} files cannot be read, and neither can
HTML reports. A value or section of the report that is not recognized stops the command with an error naming
it.{p_end}

{pstd}
The translation has been checked on SmartPLS 3 and SmartPLS 4 reports: run on the data of the report, the
command reproduces the path coefficients, outer loadings and outer weights of the report within 1e-7 (PLS and
consistent PLS, reflective and formative constructs).{p_end}


{marker options}{...}
{title:Options}

{phang}
{opt plssem} and {opt plssemc} produce a {cmd:plssem} or {cmd:plssemc} command whatever the report is (PLS or
consistent PLS); the choice is reported in the notes.

{phang}
{opt run} runs the command after displaying it. The variables of the model must be in the data in memory.

{phang}
{cmd:saving(}{it:filename}[{cmd:, replace}]{cmd:)} writes the command, preceded by the notes as comments (and
followed by the FIMIX-PLS command, if any), to a do-file; the extension {cmd:.do} is added if {it:filename} has
none.

{phang}
{opt options(string)} appends {it:string} to the options of the command, e.g. {cmd:options(digits(4))}.

{phang}
{opt nonotes} does not report (nor write to the do-file of {cmd:saving()}) the settings that are ignored.


{marker rules}{...}
{title:Translation}

{p2colset 5 36 38 2}{...}
{p2col:{it:SmartPLS report}}{it:plssem}{p_end}
{p2line}
{p2col:Outer model -1 / +1}reflective {cmd:(LV > ...)} / formative {cmd:(LV < ...)} block{p_end}
{p2col:Inner model 1 (row -> column)}{cmd:structural(}{it:column row ...}{cmd:)}{p_end}
{p2col:Outer weighting mode}{cmd:Automatic} only: Mode A for reflective, Mode B for formative constructs{p_end}
{p2col:Consistent PLS settings}{cmd:plssemc}{p_end}
{p2col:Weighting scheme}{cmd:wscheme(path}|{cmd:centroid}|{cmd:factorial)}{p_end}
{p2col:Max. number of iterations}{cmd:maxiter()}{p_end}
{p2col:Stop criterion {it:k} or 10^-{it:k}}{cmd:tol(1e-}2{it:k}{cmd:) convcrit(square)}: SmartPLS stops when the
largest change of the outer weights is below 10^-{it:k}, i.e. when the largest squared change is below
10^-2{it:k}{p_end}
{p2col:Missing data (SmartPLS 3)}casewise deletion: the default of {cmd:plssem}; mean replacement:
{cmd:missing(mean)}; others are listed. A missing value marker must be recoded to missing in Stata
({helpb mvdecode}){p_end}
{p2col:Bootstrapping samples}{cmd:boot()}; the other bootstrap settings are listed{p_end}
{p2col:FIMIX-PLS settings}the matching {cmd:estat unobshet, method(fimix) numclass() restart() maxiter() stop()}
command is displayed and returned in {cmd:r(fimix)}{p_end}
{p2col:Weighting vector}an error (weighted PLS is not available){p_end}
{p2col:Other settings}listed and ignored (data metric or type of results other than standardized, initial
weights other than 1, Lohmoeller settings, copula settings, IPMA and PLSpredict settings){p_end}
{p2line}

{pstd}
Construct names that are not valid Stata names are made valid (and listed); indicator names must be valid Stata
names. Explicit outer weighting modes, indicators shared by several constructs and higher-order constructs are not
supported yet.{p_end}


{marker examples}{...}
{title:Examples}

{pstd}Translate a report and run the command on the data of the project{p_end}
{phang2}{cmd:. }{stata `"import delimited using "Corporate reputation data.csv", clear"':import delimited using "Corporate reputation data.csv", clear}{p_end}
{phang2}{cmd:. }{stata `"mvdecode _all, mv(-99)"':mvdecode _all, mv(-99)}{p_end}
{phang2}{cmd:. }{stata `"smartpls2plssem using "Corporate reputation.xlsx", run"':smartpls2plssem using "Corporate reputation.xlsx", run}{p_end}

{pstd}A consistent PLS report, translated into a {cmd:plssem} command{p_end}
{phang2}{cmd:. }{stata `"smartpls2plssem using "Corporate reputation_PLSc.xlsx", plssem"':smartpls2plssem using "Corporate reputation_PLSc.xlsx", plssem}{p_end}


{marker results}{...}
{title:Stored results}

{pstd}
{cmd:smartpls2plssem} stores the following in {cmd:r()}:

{synoptset 15 tabbed}{...}
{p2col 5 15 19 2: Macros}{p_end}
{synopt:{cmd:r(cmd)}}the {cmd:plssem} (or {cmd:plssemc}) command{p_end}
{synopt:{cmd:r(lvs)}}the latent variables of the command{p_end}
{synopt:{cmd:r(fimix)}}the {cmd:estat unobshet} command of a FIMIX-PLS report{p_end}
{synopt:{cmd:r(version)}}the SmartPLS version (3 or 4){p_end}
{synopt:{cmd:r(file)}}the report{p_end}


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
